import gzip
from pathlib import Path
from pyliftover import LiftOver

lo = LiftOver('hg19', 'hg38')

HG19_DIR = Path("/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg19/annot_with_hg19")
HG38_DIR = Path("/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg38")

for chrom in range(1, 23):
    in_vcf  = HG19_DIR / f"chr{chrom}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz"
    out_vcf = HG38_DIR / f"chr{chrom}.dose.filter.recode.R03.bgzip.hg38.rs.vcf"

    skipped = 0
    written = 0

    with gzip.open(in_vcf, "rt") as fr, open(out_vcf, "w") as fw:
        for line in fr:
            if line.startswith("#"):
                fw.write(line)
                continue

            fields = line.rstrip("\n").split("\t")
            chrom_field, hg19_pos = fields[0], int(fields[1])

            result = lo.convert_coordinate(f"chr{chrom_field}", hg19_pos)

            if result:
                fields[1] = str(int(result[0][1]))
                fw.write("\t".join(fields) + "\n")
                written += 1
            else:
                print(f"[WARN] liftover failed: {chrom_field}:{hg19_pos}")
                skipped += 1

    print(f"[chr{chrom}] written={written}, skipped={skipped}")