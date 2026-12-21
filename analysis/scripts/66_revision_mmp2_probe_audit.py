"""Screen the three Affymetrix MMP2 probe sets against GENCODE v50 transcripts."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser
from numba import njit
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/major_revision/array"
PROBES = ROOT / "data/external/major_revision/MMP2_affymetrix_probe_sequences.tsv"
RNA = ROOT / "results/reanalysis/tcga_gtex_ecm_validation/tcga_gtex_gene_validation.tsv"
BASES = "ACGT"
N = 25
MASK = (1 << (2 * N)) - 1
SHIFT = 2 * N - 16
ALPHABET = np.full(256, -1, dtype=np.int8)
for base, code in zip(BASES.encode(), range(4)):
    ALPHABET[base] = code


def encode(seq):
    value = 0
    for base in seq:
        value = (value << 2) | BASES.index(base)
    return value


def query_index(probes):
    matches = defaultdict(list)
    complement = str.maketrans("ACGT", "TGCA")
    for i, sequence in enumerate(probes):
        for orientation, query in (("as_supplied", sequence),
                                   ("reverse_complement", sequence.translate(complement)[::-1])):
            code = encode(query)
            matches[code].append((i, orientation, 0))
            for position, base in enumerate(reversed(query)):
                for replacement in range(4):
                    if replacement != BASES.index(base):
                        variant = code ^ ((replacement ^ BASES.index(base)) << (2 * position))
                        matches[variant].append((i, orientation, N - position))
    codes = np.array(sorted(matches), dtype=np.int64)
    prefix_edges = np.searchsorted(codes, np.arange(2**16 + 1, dtype=np.int64) << SHIFT)
    return matches, codes, prefix_edges


@njit
def scan(sequence, codes, prefix_edges, alphabet):
    hits = []
    code = np.int64(0)
    valid = 0
    for i in range(len(sequence)):
        base = alphabet[sequence[i]]
        if base < 0:
            code = 0
            valid = 0
            continue
        code = ((code << 2) | base) & MASK
        valid += 1
        if valid < N:
            continue
        prefix = code >> SHIFT
        for j in range(prefix_edges[prefix], prefix_edges[prefix + 1]):
            if codes[j] == code:
                hits.append((i - N + 2, code))
                break
    return hits


def align(transcripts, probes):
    matches, codes, edges = query_index(probes.sequence)
    rows, mmp2, number = [], [], 0
    with gzip.open(transcripts, "rt", encoding="ascii") as stream:
        for number, (header, sequence) in enumerate(SimpleFastaParser(stream), 1):
            fields = header.rstrip("|").split("|")
            if len(fields) < 7 or not fields[0].startswith("ENST") or not fields[1].startswith("ENSG"):
                raise ValueError(f"Unexpected GENCODE transcript header {header[:120]}.")
            tx, gene_id, _, _, tx_name, symbol = fields[:6]
            if len(sequence) != int(fields[6]):
                raise ValueError(f"Transcript length does not match the GENCODE header for {tx}.")
            if symbol == "MMP2":
                mmp2.append(dict(transcript_id=tx, transcript_name=tx_name, gene_id=gene_id, length=len(sequence)))
            seq = np.frombuffer(sequence.upper().encode("ascii"), dtype=np.uint8)
            for start, code in scan(seq, codes, edges, ALPHABET):
                for probe_index, orientation, mismatch in matches[code]:
                    rows.append(dict(probe_index=probe_index, transcript_id=tx, gene_id=gene_id,
                                     gene_symbol=symbol, transcript_name=tx_name, transcript_length=len(seq),
                                     start_1based=start, end_1based=start + N - 1,
                                     orientation=orientation, n_mismatch=int(mismatch != 0),
                                     mismatch_position_in_query=mismatch or None))
            if number % 100_000 == 0:
                print(f"Scanned {number:,} GENCODE transcripts", flush=True)
    if number < 100_000 or not mmp2 or not rows:
        raise ValueError("Transcriptome scan is incomplete or returned no usable alignments.")
    hits = pd.DataFrame(rows).merge(probes, on="probe_index", validate="many_to_one")
    return hits, pd.DataFrame(mmp2), number


def summarize(hits, probes, transcripts):
    rows, coverage = [], []
    for probe_id, sequences in probes.groupby("probe_id"):
        for orientation in ("as_supplied", "reverse_complement"):
            subset = hits.loc[hits.probe_id.eq(probe_id) & hits.orientation.eq(orientation)]
            exact = subset.loc[subset.n_mismatch.eq(0)]
            target = exact.loc[exact.gene_symbol.eq("MMP2")]
            other = exact.loc[exact.gene_symbol.ne("MMP2")]
            near = subset.loc[subset.n_mismatch.eq(1) & subset.gene_symbol.ne("MMP2")]
            rows.append(dict(probe_id=probe_id, orientation=orientation, total_probes=len(sequences),
                             perfect_match_probes=target.probe_index.nunique(),
                             exact_offtarget_probes=other.probe_index.nunique(),
                             one_mismatch_offtarget_probes=near.probe_index.nunique(),
                             exact_offtarget_genes=";".join(sorted(other.gene_symbol.unique())),
                             one_mismatch_offtarget_genes=";".join(sorted(near.gene_symbol.unique()))))
            by_tx = target.groupby("transcript_id").probe_index.nunique()
            coverage.append(transcripts.assign(probe_id=probe_id, orientation=orientation,
                                               exact_probes=transcripts.transcript_id.map(by_tx).fillna(0).astype(int),
                                               total_probes=len(sequences)))
    return pd.DataFrame(rows), pd.concat(coverage, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transcripts", required=True, type=Path, help="Local gencode.v50.transcripts.fa.gz")
    args = parser.parse_args()
    probes = pd.read_csv(PROBES, sep="\t").rename(columns={"Probe.Set.Name": "probe_id"})
    effects = pd.read_csv(OUT / "MMP2_all_unambiguous_probes.tsv", sep="\t")
    if set(probes.probe_id) != set(effects.probe_id) or not probes.sequence.str.fullmatch(r"[ACGT]{25}").all():
        raise ValueError("Unexpected Affymetrix probe set or sequence.")
    probes = probes.reset_index(names="probe_index")
    hits, transcripts, count = align(args.transcripts, probes)
    summary, coverage = summarize(hits, probes, transcripts)
    contrasts = summary.merge(effects[["probe_id", "analysis", "logFC", "CI.L", "CI.R", "adj.P.Val"]],
                              on="probe_id", validate="many_to_one")
    for suffix, table in (("alignments", hits), ("transcript_coverage", coverage), ("summary", contrasts)):
        table.to_csv(OUT / f"MMP2_probe_{suffix}.tsv", sep="\t", index=False)
    rna = pd.read_csv(RNA, sep="\t").query("gene_symbol == 'MMP2'")
    if len(rna) != 1:
        raise ValueError("Expected one MMP2 entry in the independent gene-level RNA-seq comparison.")
    rna.assign(comparison="TCGA GBM vs pooled GTEx brain", interpretation="gene-level, cross-project").to_csv(
        OUT / "MMP2_RNAseq_context.tsv", sep="\t", index=False)
    (OUT / "MMP2_probe_audit_methods.json").write_text(json.dumps({
        "probe_package": "Bioconductor hgu133plus2probe 2.18.0",
        "transcript_reference": "GENCODE human v50 (GRCh38.p14), all transcripts",
        "transcript_file": args.transcripts.name, "transcripts_scanned": count,
        "alignment": "Ungapped full-length 25 nt window, zero or one substitution, both query orientations.",
        "limitations": "Sequence matches screen for possible off-target binding. They cannot establish its occurrence "
                       "or validate isoform-specific expression and do not cover indels or unannotated transcripts.",
    }, indent=2) + "\n", encoding="utf-8")
    print(summary.iloc[:, :6].to_string(index=False))


if __name__ == "__main__":
    main()
