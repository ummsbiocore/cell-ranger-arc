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
if (!params.configuration){params.configuration = ""} 
if (!params.transcriptome){params.transcriptome = ""} 

Channel.value(params.configuration).set{g_9_0_g_6}
g_12_1_g_10 = file(params.transcriptome, type: 'any')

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
 val configuration

output:
 val mergedList  ,emit:g_6_directory00_g_10 

exec:
// "input_name","file1","file2","file3","group","library_type"

def lines = file(configuration).readLines()
def header = lines[0].split("\t")
def rows   = lines[1..-1].collect { line ->
    def cols = line.split("\t")
    [header, cols].transpose().collectEntries()
}


mergedList = []
for (i = 0; i <rows.size(); i++) {
   def input_name = rows[i].input_name
   def library_type = rows[i].library_type
   def group = rows[i].group
   def file1 =  rows[i].file1 ? file(rows[i].file1, type: 'any') : ""
   def file2 =  rows[i].file2 ? file(rows[i].file2, type: 'any') : ""
   def file3 =  rows[i].file3 ? file(rows[i].file3, type: 'any') : ""
   def groupedTuple = []
   if (file1 && file2 && file3){
       groupedTuple = tuple(file1,file2,file3)
   } else if (file1 && file2){
       groupedTuple = tuple(file1,file2)
   } else {
       throw new IllegalStateException("file1 and file2 column not found for line in samplesheet: ${rows[i]}")
   }

  mergedList.add( tuple(group, groupedTuple, rows[i]) )
}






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

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${group}_web_summary.html$/) "10x_Genomics_Summary/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${group}_raw_feature_bc_matrix.h5$/) "raw_feature_matrix/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${group}_filtered_feature_bc_matrix.h5$/) "filtered_feature_matrix/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${group}_outs$/) "full_output/$filename"}
input:
 tuple val(group), file(reads), val(meta)
 path ref

output:
 path "${group}_web_summary.html"  ,emit:g_10_outputHTML00 
 path "${group}_raw_feature_bc_matrix.h5"  ,emit:g_10_h5_file11 
 path "${group}_filtered_feature_bc_matrix.h5"  ,emit:g_10_h5_file22 
 path "${group}_outs"  ,emit:g_10_directory33 

disk { 1000.GB * task.attempt }
container 'quay.io/viascientific/cellranger-arc:1.0.0'

script:

localmem = task.memory.toGiga() - 5

// findAll { it }  // drops null entries
// Group rows by library_type ('Gene Expression' or 'Chromatin Accessibility')
def byType = meta.groupBy { it.library_type }

def move_cmds = byType.collect { libType, rows ->
    def subdir = (libType == 'Gene Expression') ? 'RNA' : 'ATAC'
    def r1 = rows.collect { m -> m.file1 ? new File(m.file1 as String).name : null }.findAll { it }
    def r2 = rows.collect { m -> m.file2 ? new File(m.file2 as String).name : null }.findAll { it }
    def r3 = rows.collect { m -> m.file3 ? new File(m.file3 as String).name : null }.findAll { it }
    if (!r1 && !r2 && !r3) return null
    def cmds = []
    cmds << "mkdir -p ${group}/${subdir}"

    if (r1) {
        cmds << "cat ${r1.join(' ')} > ${group}/${subdir}/${group}_S1_L001_R1_001.fastq.gz"
    }
    if (r2) {
        cmds << "cat ${r2.join(' ')} > ${group}/${subdir}/${group}_S1_L001_R2_001.fastq.gz"
    }
    if (r3) {
        cmds << "cat ${r3.join(' ')} > ${group}/${subdir}/${group}_S1_L001_I2_001.fastq.gz"
    }
    cmds.join('\n')
}.findAll { it }.join('\n')

"""
${move_cmds}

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
	
cp ${group}/outs/web_summary.html ${group}_web_summary.html
cp ${group}/outs/raw_feature_bc_matrix.h5 ${group}_raw_feature_bc_matrix.h5
cp ${group}/outs/filtered_feature_bc_matrix.h5 ${group}_filtered_feature_bc_matrix.h5
mv ${group}/outs/ ${group}_outs
"""
}


workflow {


prepare_cellranger_arc(g_9_0_g_6)
g_6_directory00_g_10 = prepare_cellranger_arc.out.g_6_directory00_g_10


Cellranger_ARC_count(g_6_directory00_g_10.flatMap().groupTuple().map{ group, reads, meta -> tuple(group, reads.flatten().collect { f -> file(f) }, meta) },g_12_1_g_10)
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
