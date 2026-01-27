#!/usr/bin/env python3
"""
Merge RNA-seq splice_table into original Pangolin splice_table
- Ensembl IDs matched ignoring version
- ±1 bp positions treated as same
- Per-value merge logic as specified
- New genes fully inserted
"""

# =======================
# USER PATHS (EDIT HERE)
# =======================

ORIGINAL_SPLICE_TABLE = "splice_table_Human_org.txt"
MY_SPLICE_TABLE = "splice_table_Human.cleaned_v2.txt"
OUTPUT_SPLICE_TABLE = "splice_table_Human.cleaned_v2_merged.txt"

# =======================
# DO NOT EDIT BELOW
# =======================

from dataclasses import dataclass
from typing import Dict, List, Optional


@dataclass
class GeneLine:
    ens_full: str
    ens_base: str
    col2: str
    chrom: str
    strand: str
    start: int
    end: int
    points: Dict[int, List[str]]


def ens_base(ens: str) -> str:
    return ens.split(".", 1)[0]


def parse_points(points_str: str) -> Dict[int, List[str]]:
    out = {}
    for block in points_str.split(";"):
        if not block.strip() or ":" not in block:
            continue
        pos_s, vals_s = block.split(":", 1)
        try:
            pos = int(pos_s)
        except ValueError:
            continue
        vals = [v.strip() for v in vals_s.split(",")]
        vals = (vals + ["", "", "", ""])[:4]
        out[pos] = vals
    return out


def read_table(path: str) -> Dict[str, GeneLine]:
    genes = {}
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            p = line.rstrip().split("\t")
            if len(p) < 7:
                continue
            base = ens_base(p[0])
            genes[base] = GeneLine(
                ens_full=p[0],
                ens_base=base,
                col2=p[1],
                chrom=p[2],
                strand=p[3],
                start=int(p[4]),
                end=int(p[5]),
                points=parse_points("\t".join(p[6:])),
            )
    return genes


def to_num(v: str) -> Optional[float]:
    if v == "":
        return None
    try:
        return float(v)
    except ValueError:
        return None


def fmt(x: float) -> str:
    return f"{x:.6f}".rstrip("0").rstrip(".")


def merge_value(o_s: str, m_s: str) -> str:
    o = to_num(o_s)
    m = to_num(m_s)

    if o_s == "" and (m is None or m == 0):
        return ""
    if o is None and m is not None and m > 0:
        return fmt(m)
    if o is not None and o < 0:
        if m is None or m == 0:
            return o_s
        return fmt(m)
    if o is not None and o >= 0:
        if m is None or m == 0:
            return o_s
        return fmt(max(o, m))
    return o_s


def find_match(existing: set, pos: int) -> Optional[int]:
    for d in (0, 1, -1):
        if pos + d in existing:
            return pos + d
    return None


def merge_gene(orig: GeneLine, mine: GeneLine) -> GeneLine:
    merged = {p: v[:] for p, v in orig.points.items()}
    existing = set(merged)

    for pos, my_vals in mine.points.items():
        if not (orig.start <= pos <= orig.end):
            continue

        tgt = find_match(existing, pos)
        if tgt is None:
            tgt = pos
            merged[tgt] = ["", "", "", ""]
            existing.add(tgt)

        merged[tgt] = [
            merge_value(merged[tgt][i], my_vals[i])
            for i in range(4)
        ]

    return GeneLine(
        orig.ens_full,
        orig.ens_base,
        orig.col2,
        orig.chrom,
        orig.strand,
        orig.start,
        orig.end,
        merged,
    )


def points_to_str(points: Dict[int, List[str]]) -> str:
    return "".join(
        f"{p}:" + ",".join(points[p]) + ";"
        for p in sorted(points)
    )


def write_output():
    orig = read_table(ORIGINAL_SPLICE_TABLE)
    mine = read_table(MY_SPLICE_TABLE)

    with open(OUTPUT_SPLICE_TABLE, "w") as out:
        # keep original order
        with open(ORIGINAL_SPLICE_TABLE) as f:
            for line in f:
                if not line.strip():
                    continue
                base = ens_base(line.split("\t")[0])
                if base in orig:
                    gl = merge_gene(orig[base], mine[base]) if base in mine else orig[base]
                    out.write(
                        "\t".join([
                            gl.ens_full,
                            gl.col2,
                            gl.chrom,
                            gl.strand,
                            str(gl.start),
                            str(gl.end),
                            points_to_str(gl.points),
                        ]) + "\n"
                    )
                    orig.pop(base, None)
                    mine.pop(base, None)

        # Step 5: insert completely new genes
        for gl in mine.values():
            out.write(
                "\t".join([
                    gl.ens_full,
                    gl.col2,
                    gl.chrom,
                    gl.strand,
                    str(gl.start),
                    str(gl.end),
                    points_to_str(gl.points),
                ]) + "\n"
            )

    print("✅ Merge completed")
    print(f"📄 Output written to: {OUTPUT_SPLICE_TABLE}")


if __name__ == "__main__":
    write_output()
