# ###Mapping QTLs
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 # SETUP  (runs once, outside loop)
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 # tensorqtl.read_phenotype_bed(...)
        # │
        # ▼
 # phenotype_df                          phenotype_pos_df
 # [CpGs × samples]                      [CpGs × (chr, start, end)]
 # cols: "B_XXXXXXXXX_XX"                index: CpG probe IDs
        # │
        # │  sample ID alignment (prefix/suffix split)
        # │  genotype cols: "B_XXXXXXXXX_XX"   →  prefix="B", suffix="XXXXXXXXX_XX"
        # │  phenotype cols: "XXXXXXXXX_XX"    →  prepend matching prefix
        # ▼
 # phenotype_df  (columns renamed to "B_XXXXXXXXX_XX")
 # ✓ sample IDs now match genotype_df columns
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 # PER-CHROMOSOME LOOP  (chr 1 → 22)
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 # chr{i}.dose.filter.recode.R03.bgzip.hg38.rs  (.pgen/.pvar/.psam)
        # │
        # │  pgen.PgenReader(plink_prefix_path)
        # ▼
 # pgr.variant_df  ⚠ index auto-built by tensorQTL at read time:
 # ┌─────────────────────────────────────────────────────────┐
 # │ index name : 'variant_id'                               │
 # │ index vals : 'chr1_793394_A_G_b38'  ← coord format      │
 # │              (rsIDs from .pvar ID col are OVERWRITTEN)  │
 # │ columns    : chrom, pos, ref, alt，                      |
 # |variant_id 格式是chr_pos_ref_alt_build， 然后effect size是根据alt算的， af 也应该是根据alt算的。│
 # └─────────────────────────────────────────────────────────┘
        # │
        # │  pgr.load_genotypes()
        # ▼
 # genotype_df  [variants × samples]
        # │
        # │  genotype_df.loc[:, phenotype_df.columns]
        # ▼
 # genotype_df  (sample order matched to phenotype_df)

        # │
        # │  phenotype_pos_df['chr'] == chrom
        # ▼
 # m  (boolean mask → CpGs on this chromosome only)
 # ── variant_df fix ──────────────────────────────────────────
    # variant_df = pgr.variant_df.reset_index()
    # variant_df = variant_df.rename(columns={'id': 'variant_id'})
    # variant_df = variant_df.set_index('variant_id')
 # ────────────────────────────────────────────────────────────
        # │
        # ▼
 # cis.map_nominal(
     # genotype_df,        [variants × samples]
     # pgr.variant_df,     [variants × (chrom,pos,ref,alt)]  ← coord index
     # phenotype_df[m],    [CpGs(chrN) × samples]
     # phenotype_pos_df[m],
     # window=500000,      ±500 kb
     # output_dir=...
 # )
        # │
        # ▼
 # {output_dir}/{tissue_id}.cis_qtl_pairs.{chr}.parquet
 # ┌──────────────────────────────────────────────────────────┐
 # │ variant_id : 'rs'                                        │
 # └──────────────────────────────────────────────────────────┘
        # │
        # │  [optional post-processing]
        # │  df['variant_id'] = df['variant_id'].map(id_map)
        # ▼
 # parquet with variant_id = rsIDs  (e.g. rs3115853)
 
 
 #### cis qtls [+/-1M]
import pandas as pd
import tensorqtl
from tensorqtl import cis, pgen

resource="UVA"
cells=["Enteriendocrine","Enterocyte","Goblet","Progenitor"]
cell=cells[1]

input_dir="/data/l2_bioinfo1/liq17/MethExp/Meth_"+resource+"/Methy_CellTypes/"
output_dir="/data/l2_bioinfo1/liq17/MethExp/Meth_"+resource+"/Methy_CellTypes/tensor_sigCpGs_cis500kqtls/"+cell

# load phenotype
phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(
    input_dir+"CLX_methylation_Normal_Mucosa_BETA_BMIQ.hg38.sigCpGs."+cell+".qn.peerresidual.inv.csv.bed.gz"
)
print("Phenotype matrix:", phenotype_df.shape)
tissue_id = f'cpgs_{resource}'

# match geno and pheno IDs
chrom=22
plink_prefix_path = ('/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg38/hg19_annote_hg19_liftover_hg38/'
    + f'chr{chrom}.dose.filter.recode.R03.bgzip.hg38.rs')
# load genotype
pgr = pgen.PgenReader(plink_prefix_path)
genotype_df = pgr.load_genotypes()
prefix_list=[]
sufffix_list=[]
for item in list(genotype_df.columns):
    a,b,c=item.split("_")
    prefix_list.append(a)
    sufffix_list.append(b+"_"+c)
new_pheno_df_col=[]
for item in list(phenotype_df.columns):
    item_index=sufffix_list.index(item)
    prefix = prefix_list[item_index]
    #print(prefix+"_"+item)
    new_pheno_df_col.append(prefix+"_"+item)
phenotype_df.columns =   new_pheno_df_col  
    
for i in range(1,23):
    chrom = f'{i}'
    print("Processing", chrom)
    plink_prefix_path = ('/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg38/hg19_annote_hg19_liftover_hg38/'
        + f'chr{chrom}.dose.filter.recode.R03.bgzip.hg38.rs'
    )
    # load genotype
    pgr = pgen.PgenReader(plink_prefix_path)
    genotype_df = pgr.load_genotypes()
    # match sample order
    genotype_df = genotype_df.loc[:, phenotype_df.columns]
    print("Genotype matrix:", genotype_df.shape)
    # select phenotypes on this chromosome
    m = phenotype_pos_df['chr'] == chrom
    # fix variant_id index to use rsIDs
    variant_df = pgr.variant_df.reset_index()
    variant_df = variant_df.rename(columns={'id': 'variant_id'})
    variant_df = variant_df.set_index('variant_id')
    # run cis mapping
    cis.map_nominal(
        genotype_df,
        variant_df,
        phenotype_df[m],
        phenotype_pos_df[m],
        prefix=tissue_id,
        window=500000,          # ±500 kb (default is 1,000,000 = ±1 Mb)
        output_dir='/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/Methy_CellTypes/tensor_sigCpGs_cis500kqtls/'
    )
# tensor flow, load PLINK2 pgen format, it code ALTALT as 2, ALTREF as 1, REFREF as 0. The ALT corresponding to pvar ALT!!!