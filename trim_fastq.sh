#! /bin/bash

# given a list of single-end Illumina FASTQ files, perform the read trimming for Smart-3SEQ and save the trimmed FASTQ as new files

N_job=1 # tuned for system with no parallelism bottleneck
N_thread=$(nproc)
adapter_trim_path=cutadapt
adapter_trim_options=(
	'-n 2' # trim both sequences from the same read if applicable
	'-a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA' # TruSeq P7 adapter sequence (assumes you haven't already trimmed it in bcl2fastq!)
	'-a AAAAAAAAA' # shortened because sequencing errors may create false negatives
	"-j $N_thread"
)
umi_trim_path="pypy3 $(dirname $0)/extract_umi.py" # if pypy3 is unavailable, substitute python3 (slower)
umi_trim_options=(
	'-u 5' # UMI is 5 nt
	'-g 3' # G-overhang is 3 nt
	'-l 1' # retain all reads of at least 1 nt (let the aligner decide what to do)
)
compress_path=pigz
compress_options=(
	'-9'
	"-p $N_thread"
)

export adapter_trim_command="$adapter_trim_path ${adapter_trim_options[@]}"
export umi_trim_command="$umi_trim_path ${umi_trim_options[@]}"
export compress_command="$compress_path ${compress_options[@]}"

parallel -j $N_job --session '
	set -euo pipefail
	rootname=$(basename {} .fastq.gz)
	newname="$rootname.trimmed"
	fastq=$(readlink -f {})
	$adapter_trim_command $fastq 2> $newname.adapter.log |
	$umi_trim_command 2> $newname.umi.log |
	$compress_command > $newname.fastq.gz
	
	echo "trimmed $rootname" >&2
' ::: "$@"

