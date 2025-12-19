$HOSTNAME = ""
params.outdir = 'results'  


if (!params.readsOrBam){params.readsOrBam = ""} 
if (!params.mate){params.mate = ""} 
if (!params.genome){params.genome = ""} 
if (!params.bowtie_index){params.bowtie_index = ""} 
if (!params.bowtie2_index){params.bowtie2_index = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)

if (params.readsOrBam){
Channel
	.fromFilePairs( params.readsOrBam,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_5_0_g_2}
 (g_5_1_g42_6) = [g_5_0_g_2]
 } else {  
	g_5_0_g_2 = Channel.empty()
	g_5_1_g42_6 = Channel.empty()
 }

Channel.value(params.mate).set{g_6_1_g_2}
(g_6_0_g42_6) = [g_6_1_g_2]
g_18_0_g_17 = params.genome && file(params.genome, type: 'any').exists() ? file(params.genome, type: 'any') : ch_empty_file_1
g_18_1_g_1 = params.genome && file(params.genome, type: 'any').exists() ? file(params.genome, type: 'any') : ch_empty_file_1
g_46_1_g_17 = params.bowtie_index && file(params.bowtie_index, type: 'any').exists() ? file(params.bowtie_index, type: 'any') : ch_empty_file_2
g_47_2_g_17 = params.bowtie2_index && file(params.bowtie2_index, type: 'any').exists() ? file(params.bowtie2_index, type: 'any') : ch_empty_file_3

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 4
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process RNAFramework_Index {

input:
 path genome
 path bowtie_index
 path bowtie2_index

output:
 path "rf_index/*"  ,emit:g_17_bowtieIndex02_g_2 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

script:
processors = task.cpus

bwtv = params.RNAFramework_Index.bwtv
bwt_par = (bwtv == "") ? "${params.bwt}" : bwtv
bowtie_version = (bwtv == "bowtie2") ? "--bowtie2" : ""

ind_ch = params.RNAFramework_Index.ind_ch

prebuilt_ucsc_ind = params.RNAFramework_Index.prebuilt_ucsc_ind

host_server = params.RNAFramework_Index.host_server
server_port = params.RNAFramework_Index.server_port

preorg = params.RNAFramework_Index.preorg
genome_asm = params.RNAFramework_Index.genome_asm

gen_con = "--host ${host_server} --port ${server_port} --genome-assembly ${genome_asm} --reference ${genome}"
pre_con = "--prebuilt ${preorg}"
generate_prebuilt = (prebuilt_ucsc_ind == "false") ? gen_con : pre_con

//* @style @condition:{ind_ch="RF-Indexer",prebuilt_ucsc_ind},{prebuilt_ucsc_ind="false",host_server,server_port,genome_asm},{prebuilt_ucsc_ind="true",preorg} @multicolumn:{bwtv,ind_ch},{host_server,server_port}
"""
mkdir -p rf_index/
if [[ '${params.genome_build_rf}' == 'custom' ]]; then
    if [[ '${params.run_rfindex}' == 'yes' ]] && [[ '${bwtv}' == 'bowtie' ]] && [[ '${ind_ch}' == 'Custom' ]]; then
        bowtie-build --threads ${processors} ${genome} rf_index/genome
    elif [[ '${params.run_rfindex}' == 'yes' ]] && [[ '${bwtv}' == 'bowtie2' ]] && [[ '${ind_ch}' == 'Custom' ]]; then
        bowtie2-build --threads ${processors} ${genome} rf_index/genome
    elif [[ '${params.run_rfindex}' == 'yes' ]] && [[ '${ind_ch}' == 'RF-Indexer' ]]; then
        rf-index ${bowtie_version} --overwrite --processors ${processors} --output-dir rf_index/ ${generate_prebuilt}
        shopt -s nullglob
        for file in rf_index/*; do
            base=\${file##*/}
            ext=\${base#*.}
            mv \$file rf_index/genome.\$ext
        done
    fi
else
    if [[ '${bwt_par}' == 'bowtie' ]]; then
        cp ${bowtie_index}/* rf_index/
    elif [[ '${bwt_par}' == 'bowtie2' ]]; then
        cp ${bowtie2_index}/* rf_index/
    fi
fi

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 4
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process RNAFramework_Map {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /rf_map\/${name}.bam$/) "rf_map/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /rf_map\/logs\/.*.log$/) "rf_map/$filename"}
input:
 tuple val(name), file(reads)
 val mate
 path bowtie_index, stageAs: "rf_index/*"

output:
 tuple val(name), file("rf_map/${name}.bam")  ,emit:g_2_bamFile00_g_1 
 path "rf_map/logs/*.log" ,optional:true  ,emit:g_2_logFile11 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

script:
processors = task.cpus

//Trimming
ca5 = params.RNAFramework_Map.ca5
ca3 = params.RNAFramework_Map.ca3

//Aligner
map_b12 = params.bwt
mapper = ( map_b12 == "bowtie2" ) ? "--bowtie2" : ""

bwt_cb = params.RNAFramework_Map.bwt_cb
bwt2_cb = params.RNAFramework_Map.bwt2_cb

bsl = params.RNAFramework_Map.bsl
bowtie_seedlen = ( map_b12 == "bowtie" && bsl != "" ) ? "--bowtie-seedlen ${bsl}" : ""
bn = params.RNAFramework_Map.bn
bowtie_n = ( map_b12 == "bowtie" && bn != "" ) ? "--bowtie-n ${bn}" : ""
bv = params.RNAFramework_Map.bv
bowtie_v = ( map_b12 == "bowtie" && bv != "" ) ? "--bowtie-v ${bv}" : ""
bm = params.RNAFramework_Map.bm
bowtie_max = ( map_b12 == "bowtie" && bm != "" ) ? "--bowtie-max ${bm}" : ""
bc = params.RNAFramework_Map.bc
bowtie_chunkmbs = ( map_b12 == "bowtie" && bc != "" ) ? "--bowtie-chunkmbs ${bc}" : ""

bsl2 = params.RNAFramework_Map.bsl2
bowtie2_seedlen = ( map_b12 == "bowtie2" && bsl2 != "" ) ? "--bowtie-seedlen ${bsl2}" : ""
bN = params.RNAFramework_Map.bN
bowtie_N = ( map_b12 == "bowtie2" && bN != "" ) ? "--bowtie-N ${bN}" : ""
bD = params.RNAFramework_Map.bD
bowtie_D = ( map_b12 == "bowtie2" && bD != "" ) ? "--bowtie-D ${bD}" : ""
bR = params.RNAFramework_Map.bR
bowtie_R = ( map_b12 == "bowtie2" && bR != "" ) ? "--bowtie-R ${bR}" : ""
bmp = params.RNAFramework_Map.bmp
bowtie_mp = ( map_b12 == "bowtie2" && bmp != "" ) ? "--bowtie-mp ${bmp}" : ""
bdp = params.RNAFramework_Map.bdp
bowtie_dpad = ( map_b12 == "bowtie2" && bdp != "" ) ? "--bowtie-dpad ${bdp}" : ""
bdg = params.RNAFramework_Map.bdg
bowtie_rdg = ( map_b12 == "bowtie2" && bdg != "" ) ? "--bowtie-rdg ${bdg}" : ""
bfg = params.RNAFramework_Map.bfg
bowtie_rfg = ( map_b12 == "bowtie2" && bfg != "" ) ? "--bowtie-rfg ${bfg}" : ""
bma = params.RNAFramework_Map.bma
bowite_ma = ( map_b12 == "bowtie2" && bma != "" ) ? "--bowtie-ma ${bma}" : ""
bs = params.RNAFramework_Map.bs
bowtie_softclip = ( map_b12 == "bowtie2" && bs == "true" ) ? "--bowtie-softclip ${bs}" : ""
bd = params.RNAFramework_Map.bd
bowtie_dovetail = ( map_b12 == "bowtie2" && bd == "true" && params.mate == "paired" ) ? "--bowtie-dovetail ${bd}" : ""

bowtie_params = ( "${map_b12}" == "bowtie" ) ? "${bowtie_seedlen} ${bowtie_n} ${bowtie_v} ${bowtie_max} ${bowtie_chunkmbs}" : ""
bowtie2_params = ( "${map_b12}" == "bowtie2" ) ? "${bowtie2_seedlen} ${bowtie_N} ${bowtie_D} ${bowtie_R} ${bowtie_mp} ${bowtie_dpad} ${bowtie_rdg} ${bowtie_rfg} ${bowite_ma} ${bowtie_softclip} ${bowtie_dovetail}" : ""

other_parameters = params.RNAFramework_Map.other_parameters
mp_cb = params.RNAFramework_Map.mp_cb
mapping_params = params.RNAFramework_Map.mapping_params
all_mapping_params = ( mp_cb == "true" ) ? "--mapping-params '${mapping_params}'" : ""

//* @style @condition:{bwt_cb="true",bsl,bn,bv,bm,bc},{bwt_cb="false"},{bwt2_cb="bowtie2",bsl2,bN,bD,bR,bmp,bdp,bdg,bfg,bma,bs,bd},{bwt2_cb="false"},{mp_cb="true",mapping_params},{mp_cb="false"} @multicolumn:{ca5,ca3},{cq5,cq3},{cl,cm},{bwt_cb,bwt2_cb},{bsl,bn,bv,bm,bc},{bsl2,bN,bD,bR,bmp},{bdp,bdg,bfg,bma},{bs,bd},{bt5,bt3},{other_parameters,mp_cb,mapping_params}

"""
if [[ '${readsOrBam}' =~ 'am.gz' ]]; then
    mkdir -p rf_map/
    mv ${readsOrBam} rf_map/
    gzip -d rf_map/${name}.[b,s]am.gz
else
    ls -lh rf_index/
    rf-map ${mapper} --overwrite --keep-logs \
        --processors ${processors} \
        ${all_mapping_params} \
        --bowtie-index ./rf_index/genome \
        ${bowtie_params} \
        ${bowtie2_params} \
        --output-dir rf_map/ \
        ${readsOrBam}
fi
"""


}

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 4
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process RNAFramework_Count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/plots\/.*$/) "rf_count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*\/.*.mm|.*\/.*.mm.mmi)$/) "rf_count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/.*.rc$/) "rf_count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/.*_index.rci$/) "rf_count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/whitelists\/.*$/) "rf_count/$filename"}
input:
 tuple val(name), file(bam_file)
 path genome

output:
 path "*/plots/*"  ,emit:g_1_directory00 
 tuple file("*/*.mm"), file("*/*.mm.mmi")  ,emit:g_1_mutation11 
 path "*/*.rc"  ,emit:g_1_mutation20_g_33 
 path "*/*_index.rci"  ,emit:g_1_rc_index31_g_33 
 path "*/whitelists/*" ,optional:true  ,emit:g_1_directory44 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

when:
! params.run_rfcount || (params.run_rfcount == "yes")

script:
processors = task.cpus

primary_only_cb = params.RNAFramework_Count.primary_only_cb
primary_only = (primary_only_cb == "true") ? "--primary-only" : "" 

paired_only_cb = params.RNAFramework_Count.paired_only_cb
paired_only = (paired_only_cb == "true" && params.mate == "paired") ? "--paired-only" : "" 

properly_paired_cb = params.RNAFramework_Count.properly_paired_cb
properly_paired = (properly_paired_cb == "true" && params.mate == "paired") ? "--properly-paired" : "" 

mapping_q = params.RNAFramework_Count.mapping_q

cnt_mth = params.RNAFramework_Count.cnt_mth

//mutations
mut_orc_cb = params.RNAFramework_Count.mut_orc_cb
mut_orc = (mut_orc_cb == "true" && cnt_mth == "Mutation") ? "--out-raw-counts" : ""

mut_om_txt = params.RNAFramework_Count.mut_om_txt
mut_om = (mut_om_txt != "" && cnt_mth == "Mutation") ? "--only-mut '${mut_om_txt}'" : ""

mut_ds = params.RNAFramework_Count.mut_ds
mut_minq = params.RNAFramework_Count.mut_minq

mut_nclq_cb = params.RNAFramework_Count.mut_nclq_cb
mut_nclq = (mut_nclq_cb == "true" && cnt_mth == "Mutation") ? "--no-cov-low-qual" : ""

mut_es_cb = params.RNAFramework_Count.mut_es_cb
mut_es = (mut_es_cb == "true" && cnt_mth == "Mutation") ? "--eval-surrounding" : ""

mut_nodel_cb = params.RNAFramework_Count.mut_nodel_cb
mut_nodel = (mut_nodel_cb == "true" && cnt_mth == "Mutation") ? "--no-deletions" : ""
mut_noins_cb = params.RNAFramework_Count.mut_noins_cb
mut_noins = (mut_noins_cb == "true" && cnt_mth == "Mutation") ? "--no-deletions" : ""
mut_noamb_cb = params.RNAFramework_Count.mut_noamb_cb
mut_noamb = (mut_noamb_cb == "true" && cnt_mth == "Mutation") ? "--no-ambiguous" : ""

mut_la_cb = params.RNAFramework_Count.mut_la_cb
mut_la = (mut_la_cb == "true" && cnt_mth == "Mutation") ? "--left-align" : ""

mut_rd_cb = params.RNAFramework_Count.mut_rd_cb
mut_rd = (mut_rd_cb == "true" && cnt_mth == "Mutation") ? "--right-deletion" : ""
mut_ld_cb = params.RNAFramework_Count.mut_ld_cb
mut_rd = (mut_ld_cb == "true" && cnt_mth == "Mutation") ? "--left-deletion" : ""

mut_max_del = params.RNAFramework_Count.mut_max_del

mut_max_edit = params.RNAFramework_Count.mut_max_edit

cnt_mth_cov = (cnt_mth == "Coverage" ) ? "--coverage-only" : ""
cnt_mth_mut = (cnt_mth == "Mutation" ) ? "--count-mutations ${mut_om} --discard-shorter ${mut_ds} --min-quality ${mut_minq} ${mut_nclq} ${mut_es} ${mut_nodel} ${mut_noins} ${mut_noamb} ${mut_la} ${mut_rd} --max-deletion-len ${mut_max_del} --max-edit-distance ${mut_max_edit} --mutation-map" : ""
cnt_mth_rts = (cnt_mth == "RT-stop" ) ? "" : ""

other_parameters = params.RNAFramework_Count.other_parameters

//* @style @condition:{cnt_mth="Mutation",mut_orc_cb,mut_om_txt,mut_ds,mut_minq,mut_nclq_cb,mut_es_cb,mut_nodel_cb, mut_noins_cb,mut_noamb_cb,mut_la_cb,ut_rd_cb,mut_ld_cb,mut_max_del,mut_max_edit},{cnt_mth="Coverage"},{cnt_mth="RT-stop"} @multicolumn:{primary_only_cb,paired_only_cb,properly_paired_cb},{mut_orc_cb,mut_om_txt},{mut_ds,mut_minq,mut_nclq_cb,mut_es_cb},{mut_nodel_cb, mut_noins_cb,mut_noamb_cb,mut_la_cb},{mut_rd_cb,mut_ld_cb,mut_max_del,mut_max_edit}

"""
rf-count --overwrite --processors ${processors} \
         --output-dir '${name}/' \
         --fasta ${genome} \
         --img \
         --map-quality ${mapping_q} \
         ${cnt_mth_cov} \
         ${cnt_mth_mut} \
         ${cnt_mth_rts} \
         ${other_parameters} \
         '${name}.bam'

mv '${name}/index.rci' '${name}/${name}_index.rci'
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 4
    $MEMORY = 24
}
//* platform
//* platform
//* autofill

process RNAFramework_Norm {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/.*.xml$/) "rf_norm/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*\/.*_plots$/) "rf_norm/$filename"}
input:
 path rc_file
 path rc_index

output:
 path "*/*.xml"  ,emit:g_33_transcript_reactivity00_g_36 
 path "*/*_plots"  ,emit:g_33_directory11 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

script:
processors = task.cpus

sm = params.RNAFramework_Norm.sm
nm = params.RNAFramework_Norm.nm

rb_exp = params.RNAFramework_Norm.rb_exp
rb_txt = params.RNAFramework_Norm.rb_txt
rb = ( rb_exp == "DMS" ) ? "AC" : ( rb_exp == "SHAPE" ) ? "all" : "${rb_txt}"

ni_cb = params.RNAFramework_Norm.ni_cb
norm_independent = ( ni_cb == "true" ) ? "--norm-independent" : ""

untreated_sample_ls = params.RNAFramework_Norm.untreated_sample_ls
treated_sample_ls = params.RNAFramework_Norm.treated_sample_ls
denatured_sample_ls = params.RNAFramework_Norm.denatured_sample_ls
//* @style @condition:{rb_exp="SHAPE"},{rb_exp="DMS"},{rb_exp="Other", rb_in} @spreadsheet:{untreated_sample_ls,treated_sample_ls,denatured_sample_ls} @multicolumn:{sm,nm},{rb_exp,rb_txt},{untreated_sample_ls,treated_sample_ls,denatured_sample_ls}

unt_ls = untreated_sample_ls.join(' ')
tre_ls = treated_sample_ls.join(' ')
den_ls = denatured_sample_ls.join(' ')

other_parameters = params.RNAFramework_Norm.other_parameters

"""
for nrc in \$(ls *.rc | awk -F/ '{print \$NF}' | awk -F. '{print \$1}'); do
    mkdir -p \${nrc}
    mv \${nrc}.rc \${nrc}_index.rci \${nrc}
    mv \${nrc}/\${nrc}_index.rci \${nrc}/\${nrc}.rc.rci
done

arr_unt=(${unt_ls})
arr_tre=(${tre_ls})
arr_den=(${den_ls})

if [[ \${#arr_unt[@]} -ne \${#arr_tre[@]} ]]; then
    echo -e 'Error in the sample treatment data!\\nPlease, make sure that the samples are entered in the table correctly.'
else
    echo 'Success'

    for ((i=0; i<\${#arr_unt[@]}; i++)); do
        
        if [[ -n "\${arr_den[\$i]-}" ]]; then
            denatured_arg=\$(echo '--denatured '\${arr_den[\$i]}'/'\${arr_den[\$i]}'.rc')
        else
            denatured_arg=''
        fi
        
        rf-norm --processors ${processors} --overwrite --img \
        --scoring-method ${sm} --norm-method ${nm} \
        --reactive-bases ${rb} \
        --untreated \${arr_unt[\$i]}/\${arr_unt[\$i]}.rc \
        --treated \${arr_tre[\$i]}/\${arr_tre[\$i]}.rc \
        \${denatured_arg} \
        ${norm_independent} \
        ${other_parameters} \
        --output-dir rf_norm/

        cd rf_norm/
        xml_file=\$(ls *.xml)
        cd ..
        cp rf_norm/\${xml_file} \${arr_tre[\$i]}/\${arr_tre[\$i]}_\${arr_unt[\$i]}.xml
        rm rf_norm/\${xml_file}
        mv rf_norm/plots \${arr_tre[\$i]}/\${arr_tre[\$i]}_\${arr_unt[\$i]}_plots
    done
fi

"""


}

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 1
    $MEMORY = 16
}
//* platform
//* platform
//* autofill

process RNAFramework_Combine {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /rf_combine\/.*_combined.xml$/) "rf_combine/$filename"}
input:
 path xml_files

output:
 path "rf_combine/*_combined.xml"  ,emit:g_36_transcript_reactivity00_g_40 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

when:
!params.run_rfcombine || (params.run_rfcombine && params.run_rfcombine == "yes")

script:
processors = task.cpus

xml_ls = xml_files.join(' ')

corr = params.RNAFramework_Combine.corr
corr_option = (corr == "Pearson") ? "" : "--spearman"

logtr = params.RNAFramework_Combine.logtr
logtr_option = (logtr == "true") ? "--log-transform" : ""

other_parameters = params.RNAFramework_Combine.other_parameters

"""
rf-combine --processors ${processors} --overwrite \
${corr_option} ${logtr_option} \
${other_parameters} \
--output-dir rf_combine \
${xml_ls}

b_name=\$(basename \$(ls rf_combine) | awk -F '.xml' '{print \$1}')
mv rf_combine/\${b_name}.xml rf_combine/\${b_name}_combined.xml
"""



 

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU = 8
    $MEMORY = 32
}
//* platform
//* platform
//* autofill

process RNAFramework_Fold {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /rf_fold\/$/) "rf_fold/$filename"}
input:
 path xml_file

output:
 path "rf_fold/"  ,emit:g_40_directory00 

container "quay.io/viascientific/rnaframework_vf:1.0.0"

script:
processors = task.cpus

xml_files = xml_file.join(' ')

combined_single = ("${params.run_rfcombine}" == "yes") ? "c" : "s"

fold_mt_dd = params.RNAFramework_Fold.fold_mt_dd
fold_method = (fold_mt_dd == "ViennaRNA") ? "1" : "2"

dot_ct = params.RNAFramework_Fold.dot_ct
dot_ct_out = (dot_ct == "Connectivity table") ? "--connectivity-table" : ""

temper = params.RNAFramework_Fold.temper
slope = params.RNAFramework_Fold.slope
interc = params.RNAFramework_Fold.interc

win_fold_cb = params.RNAFramework_Fold.win_fold_cb
windowed_folding = (win_fold_cb == "true") ? "--windowed" : ""

pk_cb = params.RNAFramework_Fold.pk_cb
km_dd = params.RNAFramework_Fold.km_dd
pseudoknot_method = (km_dd == "RNA Framework") ? "1" : "2"
ke_in = params.RNAFramework_Fold.ke_in
ks_in = params.RNAFramework_Fold.ks_in
nz_cb = params.RNAFramework_Fold.nz_cb
zs_in = params.RNAFramework_Fold.zs_in
zuker = (nz_cb == "true") ? "--no-zuker" : "--zuker-suboptimal ${zs_in}"
pseudoknots = (pk_cb == "true" && km_dd == "RNA Framework") ? "--pseudoknots --pseudoknot-method ${pseudoknot_method} --subopt-delta-energy ${ke_in} --pseudoknot-suboptimal ${ks_in} ${zuker}" :
              (pk_cb == "true" && km_dd == "ShapeKnots") ? "--pseudoknots --pseudoknot-method ${pseudoknot_method}" : ""

other_parameters = params.RNAFramework_Fold.other_parameters

//* @style @condition:{pk_cb="false"},{pk_cb="true",km_dd},{km_dd="RNA Framework",ke_in,ks_in,nz_cb},{km_dd="ShapeKnots"},{nz_cb="true"},{nz_cb="false",zs_in} @multicolumn:{temper,slope,interc},{ke_in,ks_in,nz_cb,zs_in}

"""
if [[ '${combined_single}' == 'c' ]]; then
    rf-fold --processors ${processors} --overwrite --img --dotplot \
    --folding-method ${fold_method} --temperature ${temper} --slope ${slope} --intercept ${interc} \
    ${windowed_folding} ${dot_ct_out} \
    ${pseudoknots} \
    ${other_parameters} \
    --output-dir rf_fold/ \
    ${xml_file}
elif [[ '${combined_single}' == 's' ]]; then
    rf-fold --processors ${processors} --overwrite --img --dotplot \
    --folding-method ${fold_method} --temperature ${temper} --slope ${slope} --intercept ${interc} \
    ${windowed_folding} ${dot_ct_out} \
    ${pseudoknots} \
    ${other_parameters} \
    --output-dir rf_fold/ \
    ${xml_files}
fi
"""


}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 10
}
//* platform
//* platform
//* autofill

process FastQC_FastQC {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.(html|zip)$/) "fastqc/$filename"}
input:
 val mate
 tuple val(name), file(reads)

output:
 path '*.{html,zip}'  ,emit:g42_6_FastQCout04_g42_7 

container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'

when:
params.run_FastQC == "yes"

script:
oldNameArr = ""
newNameArr = ""
nameUsed = ""
filesUsed = ""
// Detect the source of the reads( reads or samplesheet_reads)
if (!name.toString().contains("NO_FILE_")){
	nameUsed = name
	filesUsed = reads
} else {
	nameUsed = sampleSheetReadName
	filesUsed = sampleSheetReads
}

if (filesUsed.name instanceof List ) {
    oldNameArr = filesUsed.name.collect{ '"' + it + '"'}.toString().replaceAll("\\[", "").replaceAll("\\]","").replaceAll(","," ") 
    newNameArr = """ "${nameUsed}.R1.fastq.gz" "${nameUsed}.R2.fastq.gz" """
} else { 
	oldNameArr = """ "${filesUsed.name}" """
	newNameArr = """ "${nameUsed}.R1.fastq.gz" """
}
finalReads = newNameArr.replaceAll('"', "")


// The total amount of allocated RAM by FastQC is equal to the number of threads defined (--threads) time the amount of RAM defined (--memory)
// https://github.com/s-andrews/FastQC/blob/1faeea0412093224d7f6a07f777fad60a5650795/fastqc#L211-L222
// Dividing the task.memory by task.cpu allows to stick to requested amount of RAM in the label
def memory_in_mb = MemoryUnit.of("${task.memory}").toUnit('MB') / task.cpus
// FastQC memory value allowed range (100 - 10000)
def fastqc_memory = memory_in_mb > 10000 ? 10000 : (memory_in_mb < 100 ? 100 : memory_in_mb)
"""
old=(${oldNameArr})
new=(${newNameArr})

# Loop through the file pairs and perform renaming
for i in "\${!old[@]}"; do
    old_file="\${old[\$i]}"
    new_file="\${new[\$i]}"

    # Check conditions to avoid overwriting
    if [[ "\$old_file" != "\$new_file" && -e "\$old_file" && ! -e "\$new_file" ]]; then
        mv "\$old_file" "\$new_file"
        echo "Renamed \$old_file to \$new_file."
    else
        echo "Skipping \$old_file."
    fi
done
ls
fastqc ${finalReads}  --threads $task.cpus --memory $fastqc_memory 
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 12
}
//* platform
//* platform
//* autofill

process FastQC_MultiQC {

input:
 path "fastqc/*"

output:
 path "multiqc_report.html" ,optional:true  ,emit:g42_7_outputHTML00 

container 'quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0'

script:
multiqc_parameters = params.FastQC_MultiQC.multiqc_parameters
"""
multiqc ${multiqc_parameters}  -d -dd 2 .
"""

}


workflow {



RNAFramework_Index(g_18_0_g_17,g_46_1_g_17,g_47_2_g_17)
g_17_bowtieIndex02_g_2 = RNAFramework_Index.out.g_17_bowtieIndex02_g_2


RNAFramework_Map(g_5_0_g_2,g_6_1_g_2,g_17_bowtieIndex02_g_2)
g_2_bamFile00_g_1 = RNAFramework_Map.out.g_2_bamFile00_g_1
g_2_logFile11 = RNAFramework_Map.out.g_2_logFile11


RNAFramework_Count(g_2_bamFile00_g_1,g_18_1_g_1)
g_1_directory00 = RNAFramework_Count.out.g_1_directory00
g_1_mutation11 = RNAFramework_Count.out.g_1_mutation11
g_1_mutation20_g_33 = RNAFramework_Count.out.g_1_mutation20_g_33
g_1_rc_index31_g_33 = RNAFramework_Count.out.g_1_rc_index31_g_33
g_1_directory44 = RNAFramework_Count.out.g_1_directory44


RNAFramework_Norm(g_1_mutation20_g_33.collect(),g_1_rc_index31_g_33.collect())
g_33_transcript_reactivity00_g_36 = RNAFramework_Norm.out.g_33_transcript_reactivity00_g_36
g_33_directory11 = RNAFramework_Norm.out.g_33_directory11


if (!(!params.run_rfcombine || (params.run_rfcombine && params.run_rfcombine == "yes"))){
g_33_transcript_reactivity00_g_36.set{g_36_transcript_reactivity00_g_40}
} else {

RNAFramework_Combine(g_33_transcript_reactivity00_g_36.collect())
g_36_transcript_reactivity00_g_40 = RNAFramework_Combine.out.g_36_transcript_reactivity00_g_40
}


RNAFramework_Fold(g_36_transcript_reactivity00_g_40.flatten())
g_40_directory00 = RNAFramework_Fold.out.g_40_directory00

g_5_1_g42_6= g_5_1_g42_6.ifEmpty(ch_empty_file_1) 


FastQC_FastQC(g_6_0_g42_6,g_5_1_g42_6)
g42_6_FastQCout04_g42_7 = FastQC_FastQC.out.g42_6_FastQCout04_g42_7


FastQC_MultiQC(g42_6_FastQCout04_g42_7.flatten().toList())
g42_7_outputHTML00 = FastQC_MultiQC.out.g42_7_outputHTML00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
