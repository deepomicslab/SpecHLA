#!/bin/bash

set -euo pipefail
###
### SpecHLA: Full-resolution HLA typing from sequencing data.
### 
### Note: 
###   1) Use HLA reads only, otherwise, it would be slow. Use ExtractHLAread.sh to extract HLA reads first.
###   2) WGS, WES, and RNASeq data are supported. 
###   3) With Exome data like WES or RNASeq, must select exon typing  (-u 0).
###   4) Short single-end read data are not supported.
###
### Usage:
###   bash SpecHLA.sh -n <sample> -1 <sample.fq.1.gz> -2 <sample.fq.2.gz> -o <outdir>
###
### Options:
###   -n        Sample ID. <required>
###   -1        The first fastq file of paired-end data. <required> 
###   -2        The second fastq file of paired-end data. <required>
###   -o        The output folder to store the typing results. Default is ./output
###   -u        Choose full-length or exon typing [0|1]. 0 indicates full-length, 1 means exon, 
###             default is 0. With Exome or RNA data, must select 1 (i.e., exon typing).
###   -p        The population of the sample [Asian, Black, Caucasian, Unknown, nonuse] for annotation. 
###             Default is Unknown, meaning use mean allele frequency in all populations. nonuse indicates  
###             only adopting mapping score and considering zero-frequency alleles. 
###   -j        Number of threads [5].
###   -F        Force fermikit de-novo assembly to run single-threaded for reproducibility.
###   -t        Pacbio fastq file.
###   -e        Nanopore fastq file.
###   -c        fwd hi-c fastq file.
###   -d        rev hi-c fastq file.
###   -x        Path of folder created by 10x demultiplexing. Prefix of the filenames of FASTQs
###             should be the same as Sample ID. Please install Longranger in the system env.
###   -w        The weight to use allele imbalance info for phasing [0-1]. Default is 0 that means 
###             not use. 1 means only use imbalance info; other values integrate reads and allele imbalance.
###   -m        The maximum mismatch number tolerated in assigning gene-specific reads. Deault
###             is 2. It should be set larger to infer novel alleles.
###   -y        The minimum different mapping score between the best and second-best aligned genes. 
###             Discard the read if the score is lower than this value. Deault is 0.1. 
###   -v        True or False. Consider long InDels if True, else only consider small variants. 
###             Default is False. 
###   -q        Minimum variant quality. Default is 0.01. Set it larger in high quality samples.
###   -s        Minimum variant depth. Default is 5.
###   -a        Use this long InDel file if provided.
###   -r        The minimum Minor Allele Frequency (MAF), default is 0.05 for full length and
###             0.1 for exon typing.
###   -k        The mean depth in a window lower than this value will be masked by N, default is 5.
###             Set 0 to avoid masking.
###   -z        Whether only mask exon region, True or False, default is False.
###   -f        The trio infromation; child:parent_1:parent_2 [Example: NA12878:NA12891:NA12892]. If provided, 
###             use trio info to improve typing. Note: use it after performing SpecHLA once already.
###   -b        Whether use database for unlinked block phasing [0|1], default is 1 (i.e., use).
###   -i        Location of the IMGT/HLA database folder, default is db.
###   -l        Whether remove all tmp files [0|1], default is 1.
###   -h        Show this message.

#   -g        Whether use G group resolution annotation [0|1], default is 0 (i.e., not use).

help() {
    sed -rn 's/^### ?//;T;p' "$0"
}

if [[ $# == 0 ]] || [[ "$1" == "-h" ]]; then
    help
    exit 1
fi

force_fermikit_single_thread=0

while getopts ":n:1:2:p:f:m:v:q:t:a:e:x:c:d:r:y:o:j:w:u:s:g:k:z:y:f:b:l:i:F" opt; do
  case $opt in
    n) sample="$OPTARG"
    ;;
    1) fq1="$OPTARG"
    ;;
    2) fq2="$OPTARG"
    ;;
    p) pop="$OPTARG"
    ;;
    m) nm="$OPTARG"
    ;;
    v) long_indel="$OPTARG"
    ;;
    q) snp_quality="$OPTARG"
    ;;
    t) tgs="$OPTARG"
    ;;
    a) sv="$OPTARG"
    ;;
    e) nanopore_data="$OPTARG"
    ;;
    x) tenx_data="$OPTARG"
    ;;
    c) hic_data_fwd="$OPTARG"
    ;;
    d) hic_data_rev="$OPTARG"
    ;;
    r) maf="$OPTARG"
    ;;
    o) given_outdir="$OPTARG"
    ;;
    j) num_threads="$OPTARG"
    ;;
    F) force_fermikit_single_thread=1
    ;;
    w) weight_imb="$OPTARG"
    ;;
    u) focus_exon="$OPTARG"
    ;;
    s) snp_dp="$OPTARG"
    ;;
    # g) trans="$OPTARG"
    # ;;
    k) mask_depth="$OPTARG"
    ;;
    z) mask_exon="$OPTARG"
    ;;
    y) mini_score="$OPTARG"
    ;;
    f) trio="$OPTARG"
    ;;
    b) use_database="$OPTARG"
    ;;
    i) db="$OPTARG"
    ;;
    l) rm_tmp="$OPTARG"
    ;;
    \?) echo "Invalid option -$OPTARG" >&2
    ;;
  esac
done


# Ensure the dir is set relative to the actual path, links should be resolved
# so that this script can be linked somewhere else.
script_path=$(dirname $(realpath $0))
dir=$(cd $script_path; pwd)
source "$dir/../spechla_env.sh"

# If in conda-env, use its libs, else go with the system libs.
if test -v CONDA_ENV; then
    export LD_LIBRARY_PATH="${CONDA_PREFIX/lib}"
fi

python_bin=$(which python3)
bin=$dir/../../bin
db=${db:-$SPECHLA_DB}
hlaref=$db/ref/hla.ref.extend.fa

if [ ${given_outdir:-NA} == NA ]
  then
    outdir=$(pwd)/output/$sample
  else
    outdir=$given_outdir/$sample   
fi
focus_exon_flag=${focus_exon:-0} # default is perform full-length typing

echo Start profiling HLA for $sample. 
mkdir -p $outdir
# exec >$outdir/$sample.log 2>&1 #redirect log info to the outdir
group='@RG\tID:'$sample'\tSM:'$sample
echo use ${num_threads:-5} threads.


# ##############check if the input fastq is empty################
if [[ ! -s $fq1 ]]; then
echo "Input fastq file is empty! Please check the reads extraction!"
echo "Note: use ExtractHLAread.sh to extract HLA-related reads with the raw reads mapped to hg38 or hg19."
exit 1
fi
# ###############################################################

# ##############check if read1 and read2 files are same ################
if [[ $fq1 == $fq2 ]]; then
echo "Error: Input read1 and read2 fastq files are the same! Please check the input files!"
exit 1
fi
# ###############################################################

# :<<!
# ################ remove the repeat read name #################
$python_bin $dir/../uniq_read_name.py $fq1 $outdir/$sample.uniq.name.R1.gz
$python_bin $dir/../uniq_read_name.py $fq2 $outdir/$sample.uniq.name.R2.gz
fq1=$outdir/$sample.uniq.name.R1.gz
fq2=$outdir/$sample.uniq.name.R2.gz
# ###############################################################



# ################### assign the reads to original gene######################################################
echo map the reads to database to assign reads to corresponding genes.
if command -v novoalign &>/dev/null; then
    _novo_dir=$(dirname $(which novoalign))
    license="$_novo_dir/novoalign.lic"
else
    license=""
fi
if [ $focus_exon_flag == 1 ];then
  database_prefix=hla_gen.format.filter.extend.DRB.no26789
else
  database_prefix=hla_gen.format.filter.extend.DRB.no26789.v2
fi
if [ -f "$license" ];then
    echo "Detect novoalign license, use novoalign."
    if [ ! -f "$db/ref/$database_prefix.ndx" ];then
        echo "Can't find ref index for novoalign, please run *bash index.sh* again."
        exit 1
    fi
    novoalign -d $db/ref/$database_prefix.ndx -f $fq1 $fq2 -F STDFQ -o SAM \
    -o FullNW -r All 100000 --mCPU ${num_threads:-5} -c 10  -g 20 -x 3  | samtools view \
    -Sb - | samtools sort -  > $outdir/$sample.map_database.bam
else
    echo "Can't detect novoalign license, use bowtie2." 
    bowtie2 --very-sensitive -p ${num_threads:-5} -k 30 -x $db/ref/$database_prefix.fasta -1 $fq1 -2 $fq2|\
    samtools view -bS -| samtools sort - >$outdir/$sample.map_database.bam
fi
samtools index $outdir/$sample.map_database.bam
$python_bin $dir/../assign_reads_to_genes.py -1 $fq1 -2 $fq2 -n $bin -o $outdir -d ${mini_score:-0.1} \
-b ${outdir}/${sample}.map_database.bam -nm ${nm:-2}
# #############################################################################################################



# ########### align the gene-specific reads to the corresponding gene reference################################
{ bwa mem -U 10000 -L 10000,10000 -R $group $hlaref $fq1 $fq2 || true; } | samtools view -H >$outdir/header.sam
#hlas=(A B C)
hlas=(A B C DPA1 DPB1 DQA1 DQB1 DRB1)
for hla in ${hlas[@]}; do
        hla_ref=$db/HLA/HLA_$hla/HLA_$hla.fa
        bwa mem -t ${num_threads:-5} -U 10000 -L 10000,10000 -R $group $hla_ref $outdir/$hla.R1.fq.gz $outdir/$hla.R2.fq.gz\
         | samtools view -bS -F 0x800 -| samtools sort - >$outdir/$hla.bam
        samtools index $outdir/$hla.bam
done
samtools merge -f -h $outdir/header.sam $outdir/$sample.merge.bam $outdir/A.bam $outdir/B.bam $outdir/C.bam\
 $outdir/DPA1.bam $outdir/DPB1.bam $outdir/DQA1.bam $outdir/DQB1.bam $outdir/DRB1.bam
samtools index $outdir/$sample.merge.bam
# ###############################################################################################################


# ################################### local assembly and realignment #################################
echo "start realignment..."
echo ""
echo "Attention: please ensure the platform can run gzip -l automatically, otherwise, it may not continue."
if [ $focus_exon_flag == 1 ];then #exon
  assemble_region=$dir/select.region.exon.txt
else # full length
  assemble_region=$dir/select.region.txt
fi
bash $dir/../run.assembly.realign.sh $sample $outdir/$sample.merge.bam $outdir 70 $assemble_region ${num_threads:-5} ${force_fermikit_single_thread:-0}
freebayes -a -f $hlaref -p 3 $outdir/$sample.realign.sort.bam > $outdir/$sample.realign.vcf && \
rm -rf $outdir/$sample.realign.vcf.gz 
bgzip -f $outdir/$sample.realign.vcf
tabix -f $outdir/$sample.realign.vcf.gz
zcat $outdir/$sample.realign.vcf.gz |grep "#" > $outdir/$sample.realign.filter.vcf
echo BAM and VCF are ready.
if [ $focus_exon_flag == 1 ];then #exon
    bcftools filter -R $dir/exon_extent.bed $outdir/$sample.realign.vcf.gz |grep -v "#" >> $outdir/$sample.realign.filter.vcf || true
else # full length
    bcftools filter\
     -t HLA_A:1000-4503,HLA_B:1000-5081,HLA_C:1000-5304,HLA_DPA1:1000-10775,HLA_DPB1:1000-12468,HLA_DQA1:1000-7492,HLA_DQB1:1000-8480,HLA_DRB1:1000-12229\
      $outdir/$sample.realign.vcf.gz |grep -v "#" >> $outdir/$sample.realign.filter.vcf || true
fi
# #####################################################################################################


# ################### assign long reads to gene ###################
if [ ${tgs:-NA} != NA ];then
    $python_bin $dir/../long_read_typing.py -r ${tgs} -n $sample -m 0 -o $outdir -j ${num_threads:-5} -a pacbio --db ${db}
fi
if [ ${nanopore_data:-NA} != NA ];then
    $python_bin $dir/../long_read_typing.py -r ${nanopore_data} -n $sample -m 0 -o $outdir -j ${num_threads:-5} -a nanopore --db ${db}
fi


bam=$outdir/$sample.realign.sort.bam
vcf=$outdir/$sample.realign.filter.vcf
# ###################### mask low-depth region #############################################
samtools depth -aa $bam>$bam.depth  
if [ $focus_exon_flag == 1 ];then my_mask_exon=True; else my_mask_exon=${mask_exon:-False}; fi
$python_bin $dir/../mask_low_depth_region.py -c $bam.depth -o $outdir -w 20 -d ${mask_depth:-5} -f $my_mask_exon



# ###################### call long indel #############################################
if [ ${long_indel:-False} == True ] && [ $focus_exon_flag != 1 ]; #don't call long indel for exon typing
    then
    port=$(date +%N|cut -c5-9)
    bfile=$outdir/$sample.long.InDel.breakpoint.txt

    if [ ${tgs:-NA} != NA ] # detect long Indel with pacbio
        then
        pbmm2 align -j ${num_threads:-5} $hlaref ${tgs:-NA} $outdir/$sample.movie1.bam --sort --sample $sample --rg '@RG\tID:movie1'
        samtools view -H $outdir/$sample.movie1.bam >$outdir/header.sam

        hlas=(A B C DPA1 DPB1 DQA1 DQB1 DRB1)
        for hla in ${hlas[@]}; do
                hla_ref=$db/HLA/HLA_$hla/HLA_$hla.fa
                pbmm2 align -j ${num_threads:-5} $hla_ref $outdir/$sample/$hla.pacbio.fq.gz $outdir/$hla.gene.bam --sort --sample $sample --rg '@RG\tID:movie1'
                samtools index $outdir/$hla.gene.bam
        done
        samtools merge -f -h $outdir/header.sam $outdir/$sample.pacbio.bam $outdir/A.gene.bam $outdir/B.gene.bam $outdir/C.gene.bam\
        $outdir/DPA1.gene.bam $outdir/DPB1.gene.bam $outdir/DQA1.gene.bam $outdir/DQB1.gene.bam $outdir/DRB1.gene.bam
        samtools index $outdir/$sample.pacbio.bam


        pbsv discover -l 100 $outdir/$sample.pacbio.bam $outdir/$sample.svsig.gz
        pbsv call -t DEL,INS -m 150 -j ${num_threads:-5} $hlaref $outdir/$sample.svsig.gz $outdir/$sample.var.vcf
        $python_bin $dir/vcf2bp.py $outdir/$sample.var.vcf $outdir/$sample.tgs.breakpoint.txt
        cat $outdir/$sample.tgs.breakpoint.txt >$bfile
    else # detect long Indel with pair end data.
        bash $dir/../ScanIndel/run_scanindel_sample.sh $sample $bam $outdir $port
        cat $outdir/Scanindel/$sample.breakpoint.txt >$bfile
    fi
else
    bfile=nothing
fi
if [ ${sv:-NA} != NA ]
    then
    bfile=$sv
fi
# #############################################################################################


# ########### phase, link blocks, calculate haplotype ratio, give typing results ##############
if [ "${maf:-}" == "" ];then
    if [ $focus_exon_flag != 1 ]; then
        my_maf=0.05
    else
        my_maf=0.1
    fi
else
    my_maf=$maf
fi

echo Minimum Minor Allele Frequency is $my_maf.
hlas=(A B C DPA1 DPB1 DQA1 DQB1 DRB1)
for hla in ${hlas[@]}; do
hla_ref=$db/ref/HLA_$hla.fa
# A gene whose phasing fails (e.g. too many blocks to link) must not abort the
# whole sample: skip it and continue, downstream annotation degrades its
# missing alleles to "no_match".
if $python_bin $dir/../phase_variants.py \
  -o $outdir \
  -b $bam \
  -s $bfile \
  -v $vcf \
  --fq1 $outdir/$hla.R1.fq.gz \
  --fq2 $outdir/$hla.R2.fq.gz \
  --gene HLA_$hla \
  --freq_bias $my_maf \
  --snp_qual ${snp_quality:-0.01} \
  --snp_dp ${snp_dp:-5} \
  --ref $hla_ref \
  --tgs ${tgs:-NA} \
  --nanopore ${nanopore_data:-NA} \
  --hic_fwd ${hic_data_fwd:-NA} \
  --hic_rev ${hic_data_rev:-NA} \
  --tenx ${tenx_data:-NA} \
  --sa $sample \
  --weight_imb ${weight_imb:-0} \
  --exon $focus_exon_flag \
  --thread_num ${num_threads:-5} \
  --use_database ${use_database:-1} \
  --trio ${trio:-None} \
  --db ${db}
then
    # Successful exit, continue the loop.
    :
else
    rc=$?
    if [ $rc -eq 1 ]; then
        echo "WARNING: phasing of HLA_$hla failed (exit code 1), continue with the remaining genes."
        echo
        echo
    else
        echo "ERROR: phasing of HLA_$hla failed with exit code $rc, aborting."
        exit $rc
    fi
fi
done
# ##################################################################################################


# ############################ annotation ####################################
echo start annotation...
# perl $dir/annoHLApop.pl $sample $outdir $outdir 2 $pop
if [ $focus_exon_flag == 1 ];then #exon
    perl $dir/annoHLA.pl -s $sample -i $outdir -p ${pop:-Unknown} -d ${db}/HLA -r exon  #-g ${trans:-0}
else
    perl $dir/annoHLA.pl -s $sample -i $outdir -p ${pop:-Unknown} -d ${db}/HLA -r whole 
fi

$python_bin $dir/g_group_annotation.py -s $sample -i $outdir -p ${pop:-Unknown} -j ${num_threads:-5} --db ${db} # g group resolution annotation
# #############################################################################


if [ ${rm_tmp:-1} == 1 ];then #exon
    bash $dir/../clear_output.sh $outdir/
fi
cat $outdir/hla.result.txt
echo $sample is done.
