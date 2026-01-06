import gzip
import pandas as pd

gtf_file = "gencode.vM38.annotation.gtf.gz"
out_file = "mouse_GRCm39_GENCODE_vM38_gene_coordinates.tsv"

records = []

with gzip.open(gtf_file, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        feature = fields[2]
        if feature != "gene":
            continue

        chrom  = fields[0]      # e.g. "1", "2", "X"
        start  = int(fields[3]) # 1-based
        end    = int(fields[4]) # inclusive
        strand = fields[6]
        attr   = fields[8]

        attrs = {}
        for item in attr.split(";"):
            item = item.strip()
            if not item:
                continue
            key, value = item.split(" ", 1)
            attrs[key] = value.strip().strip('"')

        gene_id   = attrs.get("gene_id")
        gene_name = attrs.get("gene_name")

        records.append((gene_id, gene_name, chrom, start, end, strand))

df = pd.DataFrame(records, columns=["gene_id","gene_name","chr","start","end","strand"])
df.to_csv(out_file, sep="\t", index=False)
print(f"Wrote {len(df)} genes to {out_file}")
