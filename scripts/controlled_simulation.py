from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from collections import defaultdict
import argparse
import csv
import gzip
import json
import os
import random
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT=Path(__file__).resolve().parents[1]
SIM=ROOT/"sim"
STAR=os.environ.get("ISOIR_STAR", "STAR")
SALMON=os.environ.get("ISOIR_SALMON", "salmon")
SUPPA=os.environ.get("ISOIR_SUPPA", "suppa.py")
SUPPA_PY=os.environ.get("ISOIR_SUPPA_PYTHON", sys.executable)
BASE_PY=sys.executable
REV=str.maketrans("ACGT","TGCA")

def fasta(handle,name,seq):
    handle.write(f">{name}\n")
    for start in range(0,len(seq),80):
        handle.write(seq[start:start+80]+"\n")

def cmd(cwd,name,args,env=None):
    args=list(map(str,args))
    (cwd/f"{name}.cmd.json").write_text(json.dumps(args)+"\n")
    with (cwd/f"{name}.log").open("w") as log:
        subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,cwd=cwd,check=True,env=env)

def build_reference():
    rng=random.Random(972943)
    ref=SIM/"reference"
    ref.mkdir(parents=True, exist_ok=True)
    genome=list(rng.choices("ACGT",k=96*3400+2000))
    genes=[]
    for idx,(dist,proportion,status,strength) in enumerate(product(
            ("near","far"),(.2,.5,.8),("none","A","B","both"),(.05,.15,.35,.6)),1):
        gene=f"G{idx:03d}"
        z=1000+(idx-1)*3400
        e1_len=60 if dist=="near" else 440
        a=(z+50,z+370)
        b=(z+520,z+840)
        e1=(z+1100,z+1100+e1_len)
        e2=(e1[1]+250,e1[1]+250+500)
        for left,right in [(a[1],e1[0]),(b[1],e1[0]),(e1[1],e2[0])]:
            genome[left:left+2]="GT"
            genome[right-2:right]="AG"
        for arm,first,abundance in (("A",a,proportion),("B",b,1-proportion)):
            genes.append({"gene":gene,"isoform":f"{gene}_{arm}","arm":arm,"geometry":dist,"abundance":abundance,
                          "pattern":status,"strength":strength,
                          "fraction":strength if status in (arm,"both") else 0,
                          "start":e1[1],"end":e2[0],"spliced":[first,e1,e2],
                          "retained":[first,(e1[0],e2[1])],"intron_offset":first[1]-first[0]+e1_len})
    genome="".join(genome)
    with (ref/"genome.fa").open("w") as f:
        fasta(f,"1",genome)
    for catalog in ("spliced","augmented"):
        with (ref/f"{catalog}.fa").open("w") as f,(ref/f"{catalog}.gtf").open("w") as g:
            for event in genes:
                modes=("spliced","retained") if catalog=="augmented" else ("spliced",)
                for mode in modes:
                    name=event["isoform"]+("_IR" if mode=="retained" else "")
                    exons=event[mode]
                    seq="".join(genome[x:y] for x,y in exons)
                    fasta(f,name,seq)
                    for i,(x,y) in enumerate(exons,1):
                        a=f'gene_id "{event["gene"]}"; transcript_id "{name}"; exon_number "{i}";'
                        g.write(f"1\tsim\texon\t{x+1}\t{y}\t.\t+\t.\t{a}\n")
    with (ref/"events.bed").open("w") as b,(ref/"groups.tsv").open("w") as g:
        for a,z in zip(genes[::2],genes[1::2]):
            l,h=a["start"],a["end"]
            ids=[a["isoform"],z["isoform"]]
            b.write(f'1\t{l}\t{h}\t{a["gene"]}\t{h-l}\n')
            g.write(f'1\t{a["gene"]}\t{l}-{h}\t{l}-{h}\t{ids}\n')
    (ref/"design.json").write_text(json.dumps(genes,indent=2)+"\n")
    (ref/"star").mkdir(exist_ok=True)
    if not (ref/"star/SA").exists():
        cmd(ref,"star_index",[STAR,"--runMode","genomeGenerate","--runThreadN","4","--genomeDir","star",
               "--genomeFastaFiles","genome.fa","--sjdbGTFfile","spliced.gtf","--sjdbOverhang","99",
               "--genomeSAindexNbases","7","--genomeChrBinNbits","12"])
    for mode in ("spliced","augmented"):
        if not (ref/f"{mode}_index/versionInfo.json").exists():
            cmd(ref,f"salmon_index_{mode}",[SALMON,"index","-t",f"{mode}.fa","-i",f"{mode}_index","-p","4","-k","25","--keepDuplicates"])
    if not (ref/"suppa_RI_strict.ioe").exists():
        cmd(ref,"suppa_events",[SUPPA_PY,SUPPA,"generateEvents","-i","augmented.gtf","-o","suppa","-f","ioe","-e","RI"])
    return ref,genes,genome

def mutate(seq,rng):
    return "".join(rng.choice("ACGT".replace(b,"")) if rng.random()<.002 else b for b in seq)

def generate_reads(folder,genes,genome,depth,seed):
    rng=random.Random(seed)
    counts=[]
    fragments=[]
    for event in genes:
        key=event["isoform"]
        total=round(depth*event["abundance"])
        retain=round(total*event["fraction"])
        observable=0
        for mode,n in (("spliced",total-retain),("retained",retain)):
            seq="".join(genome[x:y] for x,y in event[mode])
            boundary=event["intron_offset"]
            for _ in range(n):
                length=rng.randint(205,315)
                start=rng.randrange(len(seq)-length+1)
                left=(start,start+100)
                right=(start+length-100,start+length)
                if mode=="retained":
                    end=boundary+event["end"]-event["start"]
                    if any(x<end and y>boundary for x,y in (left,right)):
                        observable+=1
                r1=mutate(seq[left[0]:left[1]],rng)
                r2=mutate(seq[right[0]:right[1]].translate(REV)[::-1],rng)
                fragments.append((key,mode,r1,r2))
        counts.append([event[x] for x in ("gene","isoform","arm","geometry","abundance","pattern","strength","fraction",
                        "start","end")]+[total,retain,retain/total,observable])
    rng.shuffle(fragments)
    with (folder/"R1.fq").open("w") as a,(folder/"R2.fq").open("w") as b,gzip.open(
            folder/"fragment_origin.tsv.gz","wt") as f:
        f.write("fragment\tisoform\tmode\n")
        qual="I"*100
        for i,(iso,mode,r1,r2) in enumerate(fragments,1):
            name=f"F{i:09d}"
            a.write(f"@{name}\n{r1}\n+\n{qual}\n")
            b.write(f"@{name}\n{r2}\n+\n{qual}\n")
            f.write(f"{name}\t{iso}\t{mode}\n")
    table=pd.DataFrame(counts,columns=["gene","isoform","arm","geometry","abundance","pattern","strength",
           "design_fraction","start","end","true_total_fragments","true_retained_fragments","true_fraction",
           "true_intron_overlapping_fragments"])
    table.to_csv(folder/"truth.tsv",sep="\t",index=False)
    return len(fragments)

def splice_support(bam,design):
    lookup={(event["start"],event["end"]):event["gene"] for event in design}
    keys=defaultdict(set)
    expr=re.compile(r"(\d+)([MIDNSHP=X])")
    proc=subprocess.Popen(["samtools","view","-F","2308","-q","255",str(bam)],stdout=subprocess.PIPE,text=True)
    for line in proc.stdout:
        contents=line.split("\t")
        at=int(contents[3])-1
        for n,op in expr.findall(contents[5]):
            n=int(n)
            if op=="N":
                match=lookup.get((at,at+n))
                if match is not None:
                    keys[match].add(contents[0])
            if op in "MDN=X":
                at+=n
    if proc.wait():
        raise RuntimeError("samtools failed")
    return {gene:len(r) for gene,r in keys.items()}

def read_frame(file,**kwargs):
    return pd.read_csv(file,sep="\t",**kwargs)

def scores(folder,design,ref):
    truth=read_frame(folder/"truth.tsv")
    nxt=read_frame(folder/"isoir/aligned.txt")
    iso=nxt.set_index("isoform_id")["allocated_reads"].rename("isoir_allocated")
    i=read_frame(folder/"iread/aligned.ir.txt")
    i["gene"]=i["intron_id"].str.split("-").str[3]
    i=i.set_index("gene")
    b=read_frame(folder/"spliced_quant/quant.sf").set_index("Name")
    a=read_frame(folder/"augmented_quant/quant.sf").set_index("Name")
    z=truth.join(iso,on="isoform",validate="one_to_one")
    if z["isoir_allocated"].isna().any() or len(i)!=len(z)//2:
        raise ValueError("Incomplete primary simulation tools")
    z["iread_gene_count"]=z["gene"].map(i["fragments"])
    z["iread_default"]=z["gene"].map(i["retention_at_given_cutoff"])=="yes"
    z["salmon_spliced_tpm"]=z["isoform"].map(b["TPM"])
    z["salmon_aug_spliced_tpm"]=z["isoform"].map(a["TPM"])
    z["salmon_aug_retained_tpm"]=(z["isoform"]+"_IR").map(a["TPM"])
    z["salmon_aug_ratio"]=divide(z["salmon_aug_retained_tpm"],
                          z["salmon_aug_retained_tpm"]+z["salmon_aug_spliced_tpm"])
    z["junction_fragments"]=z["gene"].map(splice_support(folder/"aligned.bam",design)).fillna(0).astype(int)
    weights=divide(z["salmon_spliced_tpm"],z.groupby("gene")["salmon_spliced_tpm"].transform("sum"))
    z["isoir_allocated_splice_support"]=z["junction_fragments"]*weights
    z=exact_support_ratio(z)
    psi=read_frame(folder/"suppa.psi",index_col=0)
    psi.index=psi.index.str.split(";").str[0]
    assert psi.index.is_unique and set(psi.index)==set(z["gene"])
    z["suppa_gene_psi"]=z["gene"].map(psi.iloc[:,0])
    z.to_csv(folder/"scores.tsv",sep="\t",index=False)
    return z

def divide(a,b):
    return np.divide(a,b,out=np.zeros(len(a)),where=np.asarray(b)>0)

def exact_support_ratio(table):
    # Both pieces of support use the same within-group TPM weight.
    # Evaluate the common ratio directly so output count rounding cannot break ties.
    intronic=table.groupby("gene")["isoir_allocated"].transform("sum")
    table["isoir_support_ratio"]=divide(intronic,intronic+table["junction_fragments"])
    table.loc[table["salmon_spliced_tpm"]<=0,"isoir_support_ratio"]=0.0
    return table

def average_precision(actual,score):
    sort=np.argsort(-score,kind="stable")
    n=np.r_[np.flatnonzero(np.diff(score[sort]))+1,len(actual)]
    tp=np.cumsum(actual[sort])[n-1]
    rec=tp/sum(actual)
    return float(np.dot(np.diff(np.r_[0,rec]),tp/n))

def metrics(frame,metric,score,threshold,truth):
    actual=np.asarray(frame[truth],float)>0
    values=np.asarray(frame[score],float)
    keep=np.isfinite(values)
    actual,values=actual[keep],values[keep]
    pred=values>=threshold
    tp=int(sum(actual&pred))
    fp=int(sum(~actual&pred))
    fn=int(sum(actual&~pred))
    tn=int(sum(~actual&~pred))
    return [metric,threshold,len(actual),tp,fp,fn,tn,tp/(tp+fn) if tp+fn else None,
            tp/(tp+fp) if tp+fp else None,average_precision(actual,values) if tp+fn else None]

def correlation(frame,a,b):
    x,y=frame[a].to_numpy(),frame[b].to_numpy()
    ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<3 or not np.std(x[ok]) or not np.std(y[ok]):
        return [a,b,int(ok.sum()),None,None]
    return [a,b,int(ok.sum()),pearsonr(x[ok],y[ok]).statistic,spearmanr(x[ok],y[ok]).statistic]

def summarize(table):
    summary=[]
    cor=[]
    assign=[]
    for group,part in table.groupby(["depth","seed"],sort=True):
        for geometry,z in [("all",part),*list(part.groupby("geometry"))]:
            groups=z.groupby("gene",sort=False)
            ii=groups.agg(iread_gene_count=("iread_gene_count","first"),iread_default=("iread_default","first"),
                true_retained_fragments=("true_retained_fragments","sum"),true_total_fragments=("true_total_fragments","sum"),
                isoir_sum=("isoir_allocated","sum"),suppa_gene_psi=("suppa_gene_psi","first"),
                junction_fragments=("junction_fragments","first"),salmon_to=("salmon_aug_spliced_tpm","sum"),
                salmon_ir=("salmon_aug_retained_tpm","sum"))
            ii["true_fraction"]=ii["true_retained_fragments"]/ii["true_total_fragments"]
            ii["salmon_aug_gene_ratio"]=divide(ii["salmon_ir"],ii["salmon_ir"]+ii["salmon_to"])
            ii["isoir_gene_support_ratio"]=divide(ii["isoir_sum"],ii["isoir_sum"]+ii["junction_fragments"])
            scenarios=[("locus",ii,"iREAD_default","iread_default",1),
                 ("locus",ii,"iREAD_fragments","iread_gene_count",1),
                 ("locus",ii,"IsoIR_summed_allocated","isoir_sum",1),
                 ("locus",ii,"SUPPA2_RI_PSI","suppa_gene_psi",.05),
                 ("locus",ii,"augmented_Salmon_ratio","salmon_aug_gene_ratio",.05),
                 ("transcript",z,"IsoIR_allocated","isoir_allocated",1),
                 ("transcript",z,"IsoIR_allocated","isoir_allocated",5),
                 ("transcript",z,"IsoIR_support_ratio","isoir_support_ratio",.05),
                 ("transcript",z,"augmented_Salmon_ratio","salmon_aug_ratio",.05)]
            for universe,data,method,score,threshold in scenarios:
                summary.append([*group,geometry,universe,*metrics(data,method,score,threshold,"true_retained_fragments")])
            for subset,sub in (("all",z),("positive",z[z["true_retained_fragments"]>0])):
                for a,b in [
                    ("isoir_allocated","true_intron_overlapping_fragments"),
                    ("isoir_support_ratio","true_fraction"),
                    ("salmon_aug_ratio","true_fraction")]:
                    cor.append([*group,geometry,"transcript",subset,*correlation(sub,a,b)])
            for a in ("isoir_gene_support_ratio","suppa_gene_psi","salmon_aug_gene_ratio"):
                cor.append([*group,geometry,"locus","all",*correlation(ii,a,"true_fraction")])
            for field in ("isoir_allocated","isoir_support_ratio","salmon_aug_ratio"):
                ok=tie=wrong=0
                for _,row in z[z["pattern"].isin(("A","B"))].groupby("gene"):
                    a,b=row.sort_values("arm")[field].to_numpy()
                    if abs(a-b)<1e-8:
                        tie+=1
                    elif ("A" if a>b else "B")==row["pattern"].iloc[0]:
                        ok+=1
                    else:
                        wrong+=1
                assign.append([*group,geometry,field,ok,tie,wrong,ok/(ok+tie+wrong)])
    pd.DataFrame(summary,columns=["fragments_per_gene","seed","geometry","unit","method","threshold",
       "tested","tp","fp","fn","tn","sensitivity","precision","average_precision"]).to_csv(
           SIM/"detection_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(cor,columns=["fragments_per_gene","seed","geometry","unit","subset","score","truth","n","pearson","spearman"]).to_csv(
           SIM/"correlation_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(assign,columns=["fragments_per_gene","seed","geometry","score","correct","tied","wrong",
                    "correct_fraction"]).to_csv(SIM/"attribution_metrics.tsv",sep="\t",index=False)

def sample(ref,genes,genome,depth,seed):
    folder=SIM/f"d{depth}_s{seed}"
    folder.mkdir(exist_ok=True)
    if (folder/"scores.tsv").is_file():
        frame=exact_support_ratio(read_frame(folder/"scores.tsv"))
        frame.to_csv(folder/"scores.tsv",sep="\t",index=False)
    else:
        n=generate_reads(folder,genes,genome,depth,seed)
        if not (folder/"aligned.bam").exists():
            cmd(folder,"star",[STAR,"--runThreadN","2","--genomeDir",ref/"star","--readFilesIn","R1.fq","R2.fq",
                "--outSAMtype","BAM","SortedByCoordinate","--alignSJDBoverhangMin","3","--alignSJoverhangMin","8",
                "--outSAMunmapped","None","--limitBAMsortRAM","2000000000","--outFileNamePrefix","STAR2_"])
            (folder/"STAR2_Aligned.sortedByCoord.out.bam").rename(folder/"aligned.bam")
        cmd(folder,"bam_index",["samtools","index","aligned.bam"])
        for catalog in ("spliced","augmented"):
            cmd(folder,f"quant_{catalog}",[SALMON,"quant","-i",ref/f"{catalog}_index","-l","ISF","-1","R1.fq","-2","R2.fq",
                "--validateMappings","-p","2","-o",f"{catalog}_quant"])
        (folder/"tmp").mkdir(exist_ok=True)
        env=os.environ.copy()
        cmd(folder,"iread",[BASE_PY,os.environ["ISOIR_IREAD"],"aligned.bam",ref/"events.bed",
                       "-o","iread","-t",n,"-m","1","-s","2","-k","1"],env)
        (folder/"isoir").mkdir(exist_ok=True)
        cmd(folder,"isoir",[BASE_PY,ROOT/"src/isoir.py","aligned.bam","-o","isoir/","-g",ref/"groups.tsv",
                  "--iread_output","iread/aligned.ir.txt","-e","spliced_quant/quant.sf"])
        qt=read_frame(folder/"augmented_quant/quant.sf")[["Name","TPM"]].set_index("Name")
        qt.to_csv(folder/"augmented.tpm",sep="\t",index_label=False)
        cmd(folder,"suppa",[SUPPA_PY,SUPPA,"psiPerEvent","-i",ref/"suppa_RI_strict.ioe","-e","augmented.tpm","-o","suppa"])
        frame=scores(folder,genes,ref)
    print("completed",depth,seed,flush=True)
    return frame.assign(depth=depth,seed=seed)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--pilot",action="store_true")
    args=ap.parse_args()
    ref,genes,genome=build_reference()
    tasks=[(300,20261130)] if args.pilot else list(product((300,600,1200),(20261130,20261131,20261132)))
    with ThreadPoolExecutor(max_workers=3) as pool:
        result=list(pool.map(lambda t:sample(ref,genes,genome,*t),tasks))
    table=pd.concat(result,ignore_index=True)
    table.to_csv(SIM/"benchmark_scores.tsv.gz",sep="\t",index=False,compression="gzip")
    summarize(table)

if __name__=="__main__":
    main()
