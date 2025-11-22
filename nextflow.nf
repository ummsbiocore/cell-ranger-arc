$HOSTNAME = ""
params.outdir = 'results'  

def pathChecker(input, path, type){
	def recursive = (type == "folder") ? "--recursive" : ""
	def cmd = "mkdir -p check && mv ${input} check/. "
	if (!input || input.empty()){
		input = file(path).getName().toString()
		cmd = "mkdir -p check && cd check && ln -s ${path} ${input} && cd .."
		if (path.indexOf('s3:') > -1 || path.indexOf('S3:') >-1){
			cmd = "mkdir -p check && cd check && aws s3 cp ${recursive} ${path} ${workDir}/${input} && ln -s ${workDir}/${input} . && cd .."
		} else if (path.indexOf('http') > -1){
			slashCount = path.count("/")
			cutDir = slashCount - 2;
			cmd = "mkdir -p check && cd check && wget --no-check-certificate --secure-protocol=TLSv1 -l inf -nc -nH --cut-dirs=$cutDir -R 'index.html*' -r --no-parent --directory-prefix=\$PWD/${input} ${path}  && cd .."
		} else if (path.indexOf('gs:') > -1 || path.indexOf('GS:') >-1){
			if (type == "folder"){
				cmd = "mkdir -p check ${workDir}/${input} && cd check && gsutil rsync -r ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			} else {
				cmd = "mkdir -p check && cd check && gsutil cp ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			}
		} else if (path.indexOf('/') == -1){
			cmd = ""
		}
}
	return [cmd,input]
}
if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.configuration){params.configuration = ""} 
if (!params.transcriptome){params.transcriptome = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)

if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_1_0_g_6}
  } else {  
	g_1_0_g_6 = Channel.empty()
 }

Channel.value(params.mate).set{g_2_1_g_6}
Channel.value(params.configuration).set{g_9_2_g_6}
g_12_0_g_16 = params.transcriptome && file(params.transcriptome, type: 'any').exists() ? file(params.transcriptome, type: 'any') : ch_empty_file_1

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 3
}
//* platform
//* platform
//* autofill

process prepare_cellranger_arc {

input:
 tuple val(name), val(reads)
 val mate
 val configuration

output:
 tuple val(group), val(name), val(reads), val(meta)  ,emit:g_6_reads00_g_10 

exec:
// "input_name","group","library_type"

def lines = file(configuration).readLines()


def header = lines[0].split("\t")

def rows   = lines[1..-1].collect { line ->
    def cols = line.split("\t")
    [header, cols].transpose().collectEntries()
}

// find the row in samplesheet for this sample
def row = rows.find { it.input_name == name }
if (!row)
    throw new IllegalStateException("Sample '${name}' not found in samplesheet")

group = row.group
meta  = row






}

//* params.transcriptome =  ""  //* @input

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 10
}
//* platform
//* platform
//* autofill

process cellranger_ref_checker {

input:
 path transcriptome

output:
 path "*/${transcriptome}"  ,emit:g_16_reference01_g_10 

container 'quay.io/viascientific/pipeline_base_image:1.0'
stageInMode 'copy'

script:
(cmd1, transcriptome) = pathChecker(transcriptome, params.transcriptome, "folder")
"""
$cmd1
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 128
}
//* platform
//* platform
//* autofill

process Cellranger_ARC_count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample}_web_summary.html$/) "10x_Genomics_Summary/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample}_raw_feature_bc_matrix.h5$/) "raw_feature_matrix/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample}_filtered_feature_bc_matrix.h5$/) "filtered_feature_matrix/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample}_outs$/) "full_output/$filename"}
input:
 tuple val(group), file(rnaseq), file(atacseq),val(meta)
 path ref

output:
 path "${sample}_web_summary.html"  ,emit:g_10_outputHTML00 
 path "${sample}_raw_feature_bc_matrix.h5"  ,emit:g_10_h5_file11 
 path "${sample}_filtered_feature_bc_matrix.h5"  ,emit:g_10_h5_file22 
 path "${sample}_outs"  ,emit:g_10_directory33 

container 'quay.io/viascientific/cellranger-arc:1.0.0'
stageInMode 'copy'

script:

localmem = task.memory.toGiga()
println group
println "rnaseq: ${rnaseq}"
println "atacseq: ${atacseq}"
println meta



"""
head $rnaseq
mv ${group}/RNA .
mv ${group}/ATAC .
rmdir ${group}

echo fastqs,sample,library_type > library.csv
echo \$PWD/RNA,${group},Gene Expression >> library.csv
echo \$PWD/ATAC,${group},Chromatin Accessibility >> library.csv

cellranger-arc count \
	--id=${group} \
	--libraries=library.csv \
	--reference=${ref} \
	--localcores=${task.cpus} --localmem=${localmem}
	
cp ${sample}/outs/web_summary.html ${group}_web_summary.html
cp ${sample}/outs/raw_feature_bc_matrix.h5 ${group}_raw_feature_bc_matrix.h5
cp ${sample}/outs/filtered_feature_bc_matrix.h5 ${group}_filtered_feature_bc_matrix.h5
mv ${sample}/outs/ ${group}_outs
"""
}


workflow {


prepare_cellranger_arc(g_1_0_g_6.map{ name, reads -> def uris = reads*.toUriString(); tuple(name, uris) },g_2_1_g_6,g_9_2_g_6)
g_6_reads00_g_10 = prepare_cellranger_arc.out.g_6_reads00_g_10



cellranger_ref_checker(g_12_0_g_16)
g_16_reference01_g_10 = cellranger_ref_checker.out.g_16_reference01_g_10


Cellranger_ARC_count(g_6_reads00_g_10.groupTuple().map{ group, rnaseq, ataqseq, meta -> tuple(group, rnaseq.flatten().collect { f -> file(f) }, atacseq.flatten().collect { f -> file(f) }, meta) },g_16_reference01_g_10)
g_10_outputHTML00 = Cellranger_ARC_count.out.g_10_outputHTML00
g_10_h5_file11 = Cellranger_ARC_count.out.g_10_h5_file11
g_10_h5_file22 = Cellranger_ARC_count.out.g_10_h5_file22
g_10_directory33 = Cellranger_ARC_count.out.g_10_directory33


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
