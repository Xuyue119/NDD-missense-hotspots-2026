import argparse
import csv
import gzip
import math
import os
import sys
from collections import Counter
import pysam
from Bio.Seq import Seq
from denovonear.__main__ import load_mutation_rates,load_genes,load_gencode
from denovonear.site_specific_rates import SiteRates

# 1. Fixed references and inputs
GTF="/gdata01/user/xuy/project/2026hotspot/denovonear/ref/gencode.v38.annotation.gtf"
FASTA="/gdata01/user/xuy/project/2026hotspot/denovonear/ref/GRCh38.p13.genome.fa"
GENES="input/genes_115_denovonear.tsv"
SELECTED="input/selected_transcripts_115.tsv"
OBSERVED="input/observed_unique_SNVs_115.tsv"

GENE_RATES="output/denovonear_transcript_rates_115.tsv"
OUTPUT="output/AllPossibleMissenseSNVs_115_GRCh38.tsv.gz"

QC_GENE="output/TableStats_SiteRates_115Gene_QC.tsv"
QC_EXCLUDED="output/TableStats_SiteRates_115_Excluded.tsv"
QC_MISSING="output/TableStats_SiteRates_115_MissingObserved.tsv"

EXPECTED_GENES=115
COMP=str.maketrans("ACGT","TGCA")
BASES=set("ACGT")

# 2. Output columns
OP_COLUMNS=[
    "Gene","ENSEMBL_TRANSCRIPT","ENSEMBL_PROTEIN",
    "CHROM","POS","REF","ALT","Variant_ID",
    "Strand","Trinucleotide","CDS_position",
    "AA_position","AA_ref","AA_alt","mu_snp","Genome_build"
]
GENE_COLUMNS=[
    "Table_title","Gene","ENSEMBL_TRANSCRIPT","ENSEMBL_PROTEIN",
    "CHROM","Strand","Strand_sign","CDS_length",
    "Raw_SiteRates_candidates","Strict_missense_candidates",
    "Excluded_candidates","Stop_lost_candidates",
    "Other_nonmissense_candidates",
    "Denovonear_raw_missense_rate",
    "SiteRates_raw_missense_rate",
    "Strict_missense_rate",
    "Excluded_rate",
    "Excluded_fraction",
    "Observed_total","Observed_matched",
    "Raw_rate_QC","Strand_QC","Status"
]
EXCLUDED_COLUMNS=[
    "Table_title","Gene","ENSEMBL_TRANSCRIPT","CHROM",
    "POS","REF","ALT","Variant_ID","Strand",
    "CDS_position","AA_position",
    "Codon_ref","Codon_alt","AA_ref","AA_alt",
    "Consequence","mu_snp"
]
MISSING_COLUMNS=[
    "Table_title","Gene","CHROM","POS","REF","ALT",
    "Variant_ID","Reason"
]

# 3. Basic utilities
def complement(seq):
    return seq.translate(COMP)

def stable_id(value):
    return str(value).strip().split(".")[0]

def normal_chrom(value):
    value=str(value).strip()
    return value[3:] if value.startswith("chr") else value

def resolve_chrom(chrom,fasta):
    chrom=str(chrom)
    if chrom in fasta.references:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in fasta.references:
        return chrom[3:]
    if "chr"+chrom in fasta.references:
        return "chr"+chrom
    raise ValueError("Chromosome absent from FASTA: "+chrom)

def numeric(value):
    return format(float(value),".17g")

def save_table(path,columns,records):
    os.makedirs(os.path.dirname(path),exist_ok=True)
    with open(path,"w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=columns,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)

# 4. Read selected transcripts
def load_selected(path):
    result={}
    with open(path,newline="") as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            gene=row["Gene"].strip()
            enst=stable_id(row["ENSEMBL_TRANSCRIPT"])
            ensp=stable_id(row["ENSEMBL_PROTEIN"])
            if not gene or not enst.startswith("ENST") or not ensp.startswith("ENSP"):
                raise ValueError("Invalid selected transcript: "+str(row))
            if gene in result:
                raise ValueError("Duplicate selected gene: "+gene)
            result[gene]=(enst,ensp)
    if len(result)!=EXPECTED_GENES:
        raise ValueError(f"Expected {EXPECTED_GENES} selected genes, found {len(result)}")
    return result

# 5. Read gene-level mutation rates
def load_gene_rates(path):
    result={}
    with open(path,newline="") as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            gene=row["transcript_id"].strip()
            log_mu=float(row["missense_rate"])
            if not math.isfinite(log_mu):
                raise ValueError("Nonfinite missense rate: "+gene)
            if gene in result:
                raise ValueError("Duplicate gene-level rate: "+gene)
            result[gene]=10.0**log_mu
    if len(result)!=EXPECTED_GENES:
        raise ValueError(f"Expected {EXPECTED_GENES} gene-level rates, found {len(result)}")
    return result

# 6. Read observed unique SNVs
def load_observed(path):
    result={}
    with open(path,newline="") as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            gene=row["Gene"].strip()
            chrom=normal_chrom(row["CHROM"])
            pos=int(row["POS"])
            ref=row["REF"].strip().upper()
            alt=row["ALT"].strip().upper()
            if ref not in BASES or alt not in BASES or ref==alt:
                raise ValueError("Invalid observed SNV: "+str(row))
            key=(gene,chrom,pos,ref,alt)
            if key in result:
                raise ValueError("Duplicate observed gene-SNV: "+str(key))
            result[key]=row
    return result

# 7. Infer transcript strand from CDS versus reference genome
def infer_base_strand(cds_ref,genome_ref):
    if cds_ref==genome_ref:
        return "+"
    if cds_ref==complement(genome_ref):
        return "-"
    raise ValueError(
        f"CDS/genome reference mismatch: CDS={cds_ref}, genome={genome_ref}"
    )

# 8. Resolve SiteRates REF/ALT to coding and genomic forward strands
def resolve_alleles(site_ref,site_alt,cds_ref,genome_ref,strand):
    if strand=="+":
        if site_ref!=cds_ref or site_ref!=genome_ref:
            raise ValueError("Positive-strand SiteRates REF mismatch")
        cds_alt=site_alt
        genome_alt=site_alt
    elif strand=="-":
        if site_ref==cds_ref:
            cds_alt=site_alt
            genome_alt=complement(site_alt)
        elif site_ref==genome_ref:
            genome_alt=site_alt
            cds_alt=complement(site_alt)
        else:
            raise ValueError(
                "Negative-strand SiteRates REF matches neither CDS nor genome"
            )
    else:
        raise ValueError("Invalid inferred strand: "+str(strand))
    if cds_alt not in BASES or genome_alt not in BASES:
        raise ValueError("Invalid resolved ALT")
    if cds_alt==cds_ref or genome_alt==genome_ref:
        raise ValueError("ALT equals REF")
    if strand=="+" and cds_alt!=genome_alt:
        raise ValueError("Positive-strand ALT inconsistency")
    if strand=="-" and cds_alt!=complement(genome_alt):
        raise ValueError("Negative-strand ALT inconsistency")
    return cds_alt,genome_alt

# 9. Classify nucleotide substitutions independently
def classify_codon(aa_ref,aa_alt,codon_start,cds_length):
    if aa_ref!="*" and aa_alt!="*" and aa_ref!=aa_alt:
        return "MISSENSE"
    if aa_ref=="*" and aa_alt!="*":
        if codon_start==cds_length-3:
            return "STOP_LOST"
        return "INTERNAL_STOP_LOST"
    if aa_ref!="*" and aa_alt=="*":
        return "STOP_GAINED"
    if aa_ref==aa_alt:
        return "SYNONYMOUS_OR_STOP_RETAINED"
    return "UNCLASSIFIED"

# 10. Export one gene and perform mutation-rate QC
def export_gene(gene,tx,ensp,mut_dict,fasta,writer,seen,observed):
    cds=str(tx.cds_sequence).upper()
    if len(cds)==0 or len(cds)%3!=0:
        raise ValueError(f"{gene}: invalid CDS length {len(cds)}")
    if any(base not in BASES for base in cds):
        raise ValueError(f"{gene}: non-ACGT base in CDS")
    chrom_fasta=resolve_chrom(tx.chrom,fasta)
    chrom_out=normal_chrom(chrom_fasta)
    missense=SiteRates(tx,mut_dict)["missense"]
    site_rate=float(missense.get_summed_rate())
    raw_rates=[]
    strict_rates=[]
    excluded_rates=[]
    excluded_rows=[]
    observed_matched=set()
    candidate_count=0
    raw_count=0
    strand_seen=set()
    for site in missense:
        raw_count+=1
        cds_index=int(site["pos"])
        offset=int(site["offset"])
        site_ref=str(site["ref"]).upper()
        site_alt=str(site["alt"]).upper()
        mu=float(site["prob"])
        if offset!=0:
            raise ValueError(f"{gene}: nonzero offset in missense candidate: {site}")
        if cds_index<0 or cds_index>=len(cds):
            raise ValueError(f"{gene}: CDS position out of range: {site}")
        if site_ref not in BASES or site_alt not in BASES or site_ref==site_alt:
            raise ValueError(f"{gene}: invalid SiteRates alleles: {site}")
        if not math.isfinite(mu) or mu<=0:
            raise ValueError(f"{gene}: invalid mutation probability: {site}")
        pos=int(tx.get_position_on_chrom(cds_index,offset))
        if pos<2:
            raise ValueError(f"{gene}: invalid genomic coordinate {pos}")
        trinuc=fasta.fetch(chrom_fasta,pos-2,pos+1).upper()
        if len(trinuc)!=3 or any(b not in BASES for b in trinuc):
            raise ValueError(f"{gene}: invalid genomic context at {pos}")
        genome_ref=trinuc[1]
        cds_ref=cds[cds_index]
        strand=infer_base_strand(cds_ref,genome_ref)
        strand_seen.add(strand)
        if len(strand_seen)>1:
            raise ValueError(
                f"{gene}: inconsistent transcript strand across CDS sites"
            )
        cds_alt,genome_alt=resolve_alleles(
            site_ref,site_alt,cds_ref,genome_ref,strand
        )
        codon_start=(cds_index//3)*3
        codon_ref=cds[codon_start:codon_start+3]
        if len(codon_ref)!=3:
            raise ValueError(f"{gene}: incomplete reference codon")
        if codon_ref[cds_index%3]!=cds_ref:
            raise ValueError(f"{gene}: CDS codon-index inconsistency")
        alt_bases=list(codon_ref)
        alt_bases[cds_index%3]=cds_alt
        codon_alt="".join(alt_bases)
        aa_ref=str(Seq(codon_ref).translate())
        aa_alt=str(Seq(codon_alt).translate())
        consequence=classify_codon(
            aa_ref,aa_alt,codon_start,len(cds)
        )
        variant_id=f"{chrom_out}:{pos}:{genome_ref}:{genome_alt}"
        key=(gene,chrom_out,pos,genome_ref,genome_alt)
        if key in seen:
            raise ValueError(f"{gene}: duplicated mutation opportunity {variant_id}")
        seen.add(key)
        raw_rates.append(mu)
        if consequence=="MISSENSE":
            writer.writerow([
                gene,stable_id(tx.name),ensp,
                chrom_out,pos,genome_ref,genome_alt,
                variant_id,strand,trinuc,cds_index+1,
                cds_index//3+1,aa_ref,aa_alt,numeric(mu),"GRCh38"
            ])
            strict_rates.append(mu)
            candidate_count+=1
            if key in observed:
                observed_matched.add(key)
        else:
            excluded_rates.append(mu)
            excluded_rows.append({
                "Table_title":"SiteRates_excluded_nonmissense",
                "Gene":gene,
                "ENSEMBL_TRANSCRIPT":stable_id(tx.name),
                "CHROM":chrom_out,
                "POS":pos,
                "REF":genome_ref,
                "ALT":genome_alt,
                "Variant_ID":variant_id,
                "Strand":strand,
                "CDS_position":cds_index+1,
                "AA_position":cds_index//3+1,
                "Codon_ref":codon_ref,
                "Codon_alt":codon_alt,
                "AA_ref":aa_ref,
                "AA_alt":aa_alt,
                "Consequence":consequence,
                "mu_snp":numeric(mu)
            })
    if raw_count==0 or len(strand_seen)!=1:
        raise ValueError(f"{gene}: cannot determine strand or empty missense set")
    strand=next(iter(strand_seen))
    raw_mu=math.fsum(raw_rates)
    strict_mu=math.fsum(strict_rates)
    excluded_mu=math.fsum(excluded_rates)
    rate_qc=math.isclose(raw_mu,site_rate,rel_tol=1e-8,abs_tol=1e-15)
    conservation_qc=math.isclose(
        raw_mu,strict_mu+excluded_mu,rel_tol=1e-10,abs_tol=1e-15
    )
    if not rate_qc:
        raise ValueError(
            f"{gene}: raw SiteRates probability mismatch: "
            f"sum={raw_mu}, SiteRates={site_rate}"
        )
    if not conservation_qc:
        raise ValueError(f"{gene}: mutation probability conservation failed")
    categories=Counter(r["Consequence"] for r in excluded_rows)
    other_n=sum(
        n for consequence,n in categories.items()
        if consequence!="STOP_LOST"
    )
    observed_total=sum(1 for key in observed if key[0]==gene)
    summary={
        "Table_title":"SiteRates_44Gene_QC",
        "Gene":gene,
        "ENSEMBL_TRANSCRIPT":stable_id(tx.name),
        "ENSEMBL_PROTEIN":ensp,
        "CHROM":chrom_out,
        "Strand":strand,
        "Strand_sign":1 if strand=="+" else -1,
        "CDS_length":len(cds),
        "Raw_SiteRates_candidates":raw_count,
        "Strict_missense_candidates":candidate_count,
        "Excluded_candidates":len(excluded_rows),
        "Stop_lost_candidates":categories["STOP_LOST"],
        "Other_nonmissense_candidates":other_n,
        "Denovonear_raw_missense_rate":"",
        "SiteRates_raw_missense_rate":numeric(raw_mu),
        "Strict_missense_rate":numeric(strict_mu),
        "Excluded_rate":numeric(excluded_mu),
        "Excluded_fraction":numeric(excluded_mu/raw_mu),
        "Observed_total":observed_total,
        "Observed_matched":len(observed_matched),
        "Raw_rate_QC":"PASS" if rate_qc else "FAIL",
        "Strand_QC":"PASS",
        "Status":"PASS" if other_n==0 else "REVIEW_NONMISSENSE"
    }
    return summary,excluded_rows,observed_matched

# 11. Main procedure
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",default=OUTPUT)
    args=parser.parse_args()
    selected=load_selected(SELECTED)
    expected_rates=load_gene_rates(GENE_RATES)
    observed=load_observed(OBSERVED)
    transcripts=load_genes(GENES)
    if set(selected)!=set(expected_rates):
        raise ValueError("Selected genes differ from denovonear rate genes")
    if set(selected)!=set(transcripts):
        raise ValueError("Selected genes differ from denovonear input genes")
    if any(key[0] not in selected for key in observed):
        raise ValueError("Observed variants include genes outside selected 44")
    print("Selected genes:",len(selected),flush=True)
    print("Observed unique SNVs:",len(observed),flush=True)
    mut_dict=load_mutation_rates(None)
    gencode=load_gencode(transcripts,GTF,FASTA)
    summaries=[]
    all_excluded=[]
    all_observed_matched=set()
    overall_pass=True
    os.makedirs(os.path.dirname(args.output) or ".",exist_ok=True)
    temporary_output=args.output+".partial"
    try:
        with pysam.FastaFile(FASTA) as fasta:
            with gzip.open(temporary_output,"wt",newline="") as handle:
                writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
                writer.writerow(OP_COLUMNS)
                for gene in sorted(selected):
                    enst,ensp=selected[gene]
                    gene_obj=gencode[gene]
                    target=set(transcripts[gene])
                    txs=[
                        tx for tx in gene_obj.transcripts
                        if stable_id(tx.name) in target
                    ]
                    if len(txs)!=1:
                        raise ValueError(
                            f"{gene}: expected one transcript; found {len(txs)}"
                        )
                    tx=txs[0]
                    if stable_id(tx.name)!=enst:
                        raise ValueError(
                            f"{gene}: transcript ID disagrees with selected table"
                        )
                    summary,excluded,matched=export_gene(
                        gene,tx,ensp,mut_dict,fasta,
                        writer,set_global,observed
                    )
                    expected=expected_rates[gene]
                    actual=float(summary["SiteRates_raw_missense_rate"])
                    if not math.isclose(
                        actual,expected,rel_tol=1e-7,abs_tol=1e-14
                    ):
                        summary["Raw_rate_QC"]="FAIL"
                        summary["Status"]="FAIL_RATE"
                        overall_pass=False
                    summary["Denovonear_raw_missense_rate"]=numeric(expected)
                    if summary["Status"]!="PASS":
                        overall_pass=False
                    summaries.append(summary)
                    all_excluded.extend(excluded)
                    all_observed_matched.update(matched)
                    print(
                        f'{gene}\tstrand={summary["Strand"]}'
                        f'\tstrict_n={summary["Strict_missense_candidates"]}'
                        f'\tstop_lost_n={summary["Stop_lost_candidates"]}'
                        f'\tother_n={summary["Other_nonmissense_candidates"]}'
                        f'\tobserved={summary["Observed_matched"]}/'
                        f'{summary["Observed_total"]}'
                        f'\tstatus={summary["Status"]}',
                        flush=True
                    )
        missing_keys=sorted(set(observed)-all_observed_matched)
        missing_rows=[]
        for gene,chrom,pos,ref,alt in missing_keys:
            missing_rows.append({
                "Table_title":"SiteRates_missing_observed",
                "Gene":gene,
                "CHROM":chrom,
                "POS":pos,
                "REF":ref,
                "ALT":alt,
                "Variant_ID":f"{chrom}:{pos}:{ref}:{alt}",
                "Reason":"NOT_IN_STRICT_MISSENSE_BACKGROUND"
            })
        save_table(QC_GENE,GENE_COLUMNS,summaries)
        save_table(QC_EXCLUDED,EXCLUDED_COLUMNS,all_excluded)
        save_table(QC_MISSING,MISSING_COLUMNS,missing_rows)
        if missing_rows:
            overall_pass=False
        if len(summaries)!=EXPECTED_GENES:
            overall_pass=False
        print("=== FINAL QC SUMMARY ===",flush=True)
        print("Genes evaluated:",len(summaries),flush=True)
        print("Positive-strand genes:",sum(r["Strand"]=="+" for r in summaries),flush=True)
        print("Negative-strand genes:",sum(r["Strand"]=="-" for r in summaries),flush=True)
        print("Strict missense candidates:",sum(int(r["Strict_missense_candidates"]) for r in summaries),flush=True)
        print("Excluded nonmissense candidates:",len(all_excluded),flush=True)
        print("Missing observed SNVs:",len(missing_rows),flush=True)
        print("Gene QC:",QC_GENE,flush=True)
        print("Excluded QC:",QC_EXCLUDED,flush=True)
        print("Missing QC:",QC_MISSING,flush=True)
        if not overall_pass:
            raise RuntimeError(
                "QC NOT PASSED. Diagnostic tables saved; "
                "final opportunity background NOT published."
            )
        os.replace(temporary_output,args.output)
        print("ALL QC PASSED",flush=True)
        print("Final output:",args.output,flush=True)
    finally:
        if os.path.exists(temporary_output):
            os.remove(temporary_output)

# 12. Execute
if __name__=="__main__":
    set_global=set()
    main()
