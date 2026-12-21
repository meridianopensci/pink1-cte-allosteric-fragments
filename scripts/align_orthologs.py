# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81"]
# ///
from pathlib import Path
from Bio import SeqIO, Align


def main():
    ws = Path(__file__).resolve().parent.parent
    recs = list(SeqIO.parse(ws / "data/docking/ser495/pink1_orthologs.fasta", "fasta"))
    hum = [r for r in recs if "Q9BXM7" in r.id][0]
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-0.5)
    print("Human 485-510:", hum.seq[484:510])
    for r in recs:
        aln = aligner.align(hum.seq, r.seq)[0]
        h_idx = 0
        mapped = []
        for a, b in zip(aln[0], aln[1]):
            if a != "-":
                if 484 <= h_idx < 510:
                    mapped.append(b)
                h_idx += 1
        mstr = "".join(mapped)
        print(f"{r.id:30s} | {mstr} | S495={mapped[10]} K496={mapped[11]}")


if __name__ == "__main__":
    main()
