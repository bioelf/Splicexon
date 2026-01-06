import gzip
import pandas as pd

# Change this to your actual downloaded file name
gff3_file = "Rattus_norvegicus.GRCr8.115.gff3.gz"
out_file  = "rat_GRCr8_Ens115_gene_coordinates.tsv"

records = []

with gzip.open(gff3_file, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue

        seqid, source, feature, start, end, score, strand, phase, attrs = fields

        # keep only gene features
        if feature != "gene":
            continue

        # parse attributes string (GFF3 key=value;key2=value2;...)
        attr_dict = {}
        for item in attrs.split(";"):
            if not item:
                continue
            if "=" not in item:
                continue
            key, value = item.split("=", 1)
            attr_dict[key] = value

        gene_id   = attr_dict.get("ID")        # e.g. ENSRNOG0000...
        gene_name = attr_dict.get("Name")      # gene symbol, if present

        records.append(
            (
                gene_id,
                gene_name,
                seqid,              # chromosome / scaffold name
                int(start),
                int(end),
                strand
            )
        )

df = pd.DataFrame(
    records,
    columns=["gene_id", "gene_name", "chr", "start", "end", "strand"]
)

df.to_csv(out_file, sep="\t", index=False)
print(f"Wrote {len(df)} genes to {out_file}")
