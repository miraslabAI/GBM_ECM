"""Screen flagged ECM-12 probe sets and alternatives against the transcriptome."""

import argparse
import gzip
import importlib
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser
import numpy as np
import pandas as pd


mapper=importlib.import_module("66_revision_mmp2_probe_audit")
ROOT=mapper.ROOT
OUT=ROOT/"results/major_revision/focused_revision"
PROBES=mapper.PROBES.with_name("ECM12_flagged_and_alternate_probe_sequences.tsv")


def align(fasta,probes):
    match,code,edges=mapper.query_index(probes.sequence)
    records=[]
    transcripts=0
    with gzip.open(fasta,"rt",encoding="ascii") as stream:
        for transcripts,(header,seq) in enumerate(SimpleFastaParser(stream),1):
            fields=header.rstrip("|").split("|")
            if len(fields)<7 or not fields[0].startswith("ENST") or len(seq)!=int(fields[6]):
                raise ValueError(f"Unexpected GENCODE FASTA header: {header[:120]}")
            tx, gene_id,_,_,_,symbol=fields[:6]
            sequence=np.frombuffer(seq.upper().encode("ascii"),dtype=np.uint8)
            for start,key in mapper.scan(sequence,code,edges,mapper.ALPHABET):
                for row,strand,mismatch in match[key]:
                    records.append((row,tx,gene_id,symbol,start,strand,mismatch))
            if transcripts%100000==0:
                print(f"Scanned {transcripts:,} transcripts",flush=True)
    if transcripts<100000 or not records:
        raise ValueError("Transcriptome was incomplete or returned no alignments.")
    hits=pd.DataFrame(records,columns=["probe_index","transcript","gene_id","matched_symbol","tx_start",
                                      "orientation","mismatch_pos"])
    return hits.merge(probes,on="probe_index",validate="many_to_one"),transcripts


def summarize(probes,hits,ledger):
    rows=[]
    for (gene,p),definition in probes.groupby(["gene","probe_id"]):
        subset=hits[hits.probe_id.eq(p)]
        for strand in ("as_supplied","reverse_complement"):
            found=subset[subset.orientation.eq(strand)]
            target=found.matched_symbol.eq(gene)
            exact=found.mismatch_pos.eq(0)
            target_hits=found[target&exact]
            off=found[~target&exact]
            near=found[~target&~exact]
            total=len(definition)
            rows.append(dict(gene=gene,probe_id=p,orientation=strand,n_probes=total,
                n_exact_target=target_hits.probe_index.nunique(),
                fraction_exact_target=target_hits.probe_index.nunique()/total,
                n_target_transcripts=target_hits.transcript.nunique(),
                n_exact_other=off.probe_index.nunique(),n_near_other=near.probe_index.nunique(),
                other_exact_symbols=";".join(sorted(off.matched_symbol.unique())),
                other_near_symbols=";".join(sorted(near.matched_symbol.unique()))))
    summary=pd.DataFrame(rows)
    ranked=summary.sort_values(["gene","n_exact_other","fraction_exact_target","n_near_other",
                               "n_target_transcripts","probe_id","orientation"],
                              ascending=[True,True,False,True,False,True,True])
    # Require at least half the probes to map exactly, with no exact off-target hits.
    best=ranked[ranked.n_exact_other.eq(0)&ranked.fraction_exact_target.ge(.5)].drop_duplicates("gene")
    pick=ledger[["gene","limma_probe"]].merge(best[["gene","probe_id","orientation"]],on="gene",how="left",
                                             validate="one_to_one").rename(columns={"probe_id":"sequence_selected_probe"})
    return summary,pick


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--transcripts",required=True,type=Path)
    args=p.parse_args()
    a=mapper.OUT
    led=pd.read_csv(a/"ECM12_selection_and_classification.tsv",sep="\t")
    led=led.loc[led.limma_probe.str.contains(r"_[sx]_at$")]
    probes=pd.read_csv(PROBES,sep="\t").reset_index(names="probe_index")
    if not probes.sequence.str.fullmatch(r"[ACGT]{25}").all() or set(led.gene)!=set(probes.gene):
        raise ValueError("Invalid probe sequence or roster.")
    hits,count=align(args.transcripts,probes)
    summary,pick=summarize(probes,hits,led)
    effects=[]
    for scope in ("two_control_series","deduplicated_histology"):
        observed=pd.read_csv(a/f"{scope}_all_probes.tsv",sep="\t")
        observed=observed[["probe_id","logFC","CI.L","CI.R","adj.P.Val","n_arrays"]]
        for label in ("limma_probe","sequence_selected_probe"):
            compare=pick.merge(observed,left_on=label,right_on="probe_id",how="left",validate="many_to_one")
            effects.append(compare.assign(analysis=scope,selection=label))
    OUT.mkdir(exist_ok=True)
    hits.to_csv(OUT/"ECM12_flagged_probe_alignments.tsv.gz",sep="\t",index=False)
    summary.assign(reference_transcripts=count).to_csv(OUT/"ECM12_flagged_probe_specificity.tsv",sep="\t",index=False)
    pd.concat(effects,ignore_index=True).to_csv(OUT/"ECM12_sequence_selected_probe_effects.tsv",sep="\t",index=False)
    print(pick.to_string(index=False))


if __name__=="__main__":
    main()
