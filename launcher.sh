#!/bin/bash 
printf "\033[2J\033[H"
normal=$(printf "\033[0m")
blue=$(printf "\033[0;34m")
yellow=$(printf "\033[0;33m")
red=$(printf "\033[0;31m")

: << COMMENT

This script is designed to process FASTQ files using kraken2 for taxonomic classification. 
It supports both single-end and paired-end sequencing technologies and allows users to specify the taxonomic level of 
interest (species, genus, or family). 
The script also provides options to skip the kraken2 analysis and only merge the counts files.
Getting the statistics required from a SAMPLEINFO (TSV) file to be provided by the user. Format should be as follows:

SampleID    Group
sample1     WT  
sample2     WT
sample3     KO
sample4     KO

Final report will be generated using the merged counts file and the statistics calculated as HTML file.

COMMENT

help(){
cat << EOF

${blue}bash $0 [options]${normal}

${blue}Options:${normal}
${blue}  -i, --input       ${yellow}Input folder containing the FASTQ files
${blue}  -o, --output      ${yellow}Output folder for the results
${blue}  -t, --technology  ${yellow}Sequencing technology (single-end, paired-end)
${blue}  -d, --database    ${yellow}Taxon database to be used (absolute path)
${blue}  --taxon           ${yellow}Taxonomic level to extract (species, genus, family)
${blue}  --skip-kraken     ${yellow}Skip kraken2 analysis and only merge the counts files
${blue}  --statistics      ${yellow}Calculate statistics on the merged counts file
${blue}  --report          ${yellow}Generate a report from the merged counts file and the statistics
${blue}  -h, --help        ${yellow}Show this help message and exit
${blue}  -v, --version     ${yellow}Show version information and exit${normal}

${blue}Usage example: ${normal}
${blue}bash launcher.sh --output parkinson_results/ --skip-kraken --statistics --taxon genus --input /parkinson_dataset/ --report${normal}

EOF
exit
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--input) input_folder="$2"; shift 2;;
    -o|--output) output_folder="$2"; shift 2;;
    -t|--technology) technology="$2"; shift 2;;
    -d|--database) database="$2"; shift 2;;
    --taxon) taxon="$2"; shift 2;;
    --skip-kraken) skip_kraken=true; shift;;
    --statistics) statistics=true; shift;;
    --report) report=true; shift;;
    -h|--help) help;;
    -v|--version) echo "Version: 1.0.0"; exit;;
    *) echo "Unknown option: $1"; help;;
  esac
done

#CHECK IF REQUIRED ARGUMENTS ARE PROVIDED
[[ -z "$input_folder" && -z "$output_folder" ]] && help
[[ -z "$technology" ]] && technology="paired-end"
[[ -z "$skip_kraken" && -z "$database" ]] && echo "Error: Database not specified. Please provide a database using the -d or --database option." && exit 
[[ -z "$taxon" ]] && taxon="species"
[[ $technology != "single-end" && $technology != "paired-end" ]] && echo "Error: Invalid technology. Please choose between 'single-end' or 'paired-end'." && exit

#CHECK IF INPUT FOLDER EXISTS
if [[ ! -d "$input_folder" && -z "$skip_kraken" ]]; then
  echo "${red}Error: Input folder '$input_folder' does not exist.${normal}"
  exit
fi

#CHECK IF OUTPUT FOLDER EXISTS, IF NOT CREATE IT
if [[ ! -d "$output_folder" ]]; then
  mkdir -p "$output_folder"
fi

#GETS THE SAMPLENAMES
[[ $technology == "single-end" ]] && samples=$(ls $input_folder | sort | uniq)
[[ $technology == "paired-end" ]] && samples=$(ls $input_folder | cut -d'_' -f1 | sort | uniq)

#CHECK IF REQUIRED TOOLS ARE INSTALLED
if [[ -z "$skip_kraken" ]]; then
	#CHECKS KRAKEN2 INSTALLATION
	kraken2=$(which kraken2)
	if [[ $? -ne 0 ]]; then
		kraken2=$(alias | grep "kraken2" | cut -d'=' -f2 | xargs)
	fi
	[[ -z "$kraken2" ]] && read -e -p "${blue}kraken2 not found, please provide the path to kraken2 binary:${normal} " kraken2 
	ls ${kraken2} >/dev/null 2>&1
	if [[ $? -ne 0 ]]; then
		echo "${red}Error: kraken2 binary not found at '$kraken2'.${normal}"
		exit 1
	fi
	#LAUNCH KRAKEN2 ANALYSIS
	for sample in $samples;do
		echo "${blue}processing sample: $sample${normal}"
		fwd=$(ls $input_folder | grep $sample | sort | sed -n '1p')
		[[ $technology == "paired-end" ]] && rev=$(ls $input_folder | grep $sample | sort | sed -n '2p')
		# Run kraken2
		if [[ $technology == "single-end" ]]; then
	    	kraken2 --report $output_folder/$sample.tsv --use-mpa-style --db $database $input_folder/$fwd &> /dev/null
		else
	    	kraken2 --paired --report $output_folder/$sample.tsv --use-mpa-style --db $database $input_folder/$fwd $input_folder/$rev &> /dev/null
		fi
		#taxonomic level to extract
		if [[ $taxon == "species" ]]; then
	    	paste <(grep -P "s__[a-zA-Z]+" $output_folder/$sample.tsv | cut -f2) <(grep -P "s__[a-zA-Z]+" $output_folder/$sample.tsv | cut -f1 | tr '|' '\t' | sed 's/d__//g;s/k__//g;s/p__//g;s/c__//g;s/o__//g;s/f__//g;s/g__//g;s/s__//g') > $output_folder/${sample}_counts.tsv
		elif [[ $taxon == "genus" ]]; then
	    	paste <(grep -P "g__[a-zA-Z]+\t" $output_folder/$sample.tsv | cut -f2) <(grep -P "g__[a-zA-Z]+\t" $output_folder/$sample.tsv | cut -f1 | tr '|' '\t' | sed 's/d__//g;s/k__//g;s/p__//g;s/c__//g;s/o__//g;s/f__//g;s/g__//g;s/s__//g') > $output_folder/${sample}_counts.tsv
		elif [[ $taxon == "family" ]]; then
	    	paste <(grep -P "f__[a-zA-Z]+\t" $output_folder/$sample.tsv | cut -f2) <(grep -P "f__[a-zA-Z]+\t" $output_folder/$sample.tsv | cut -f1 | tr '|' '\t' | sed 's/d__//g;s/k__//g;s/p__//g;s/c__//g;s/o__//g;s/f__//g;s/g__//g;s/s__//g') > $output_folder/${sample}_counts.tsv
		else
	    	echo "${red}Error: Taxonomic level not supported. Please choose between species, genus or family.${normal}"
	    	exit
		fi
	done
fi
paste <(echo "ID") <(echo $samples | tr ' ' '\t') > $output_folder/merged_counts.tsv
echo "${blue}Merging counts files...${normal}"
while read line;do
	counts=""
	for i in $samples; do 
		count=$(grep "$line$" $output_folder/${i}_counts.tsv | cut -f1)
		[[ -z $count ]] && count=0
		counts="$counts\t$count"
		counts="${counts#\\t}" # Remove leading tab
	done
	printf "$line\t$counts\n"
done < <(cat $output_folder/*_counts.tsv | rev | cut -f1 | rev | sort | uniq) >> $output_folder/merged_counts.tsv

echo "${blue}All samples processed. Results are in the output folder: $output_folder${normal}"

#APPLY GENERAL STATS
if [[ -n $statistics ]]; then
	printf "\033[2J\033[H"
	echo "${blue}Calculating statistics on the merged counts file...${normal}" 
	read -e -p "${blue}Please, provide the path to the sample-info file: ${normal}" sample_info
	[[ ! -f $sample_info ]] && echo "${red}Error: Sample-info file '$sample_info' does not exist.${normal}" && exit
	Rscript statistics_parkinson.R --input $output_folder/merged_counts.tsv --output $output_folder/STATS --sample-info $sample_info
fi

#CREATE REPORT
if [[ -n $report ]];then
	[[ ! -d $output_folder/STATS ]] && echo "Statistics have not been applied, report cannot be created" && exit
	number_of_samples=$(ls $input_folder | cut -d'_' -f1 | sort | uniq | wc -l)
cat << EOF > $output_folder/report.Rmd
<font face="lato" size="3"> 

### **REPORT SUMMARY**

- **Input folder:** $input_folder
- **Output folder:** $output_folder
- **Sequencing technology:** $technology
- **Database used:** $database
- **Taxonomic level:** $taxon
- **Number of samples:** $number_of_samples

&nbsp;

### **MERGED COUNTS FILE**

The following table contains the merged counts:

\`\`\` {r merged_counts, echo=FALSE}
library(DT)
merged_counts <- read.table("merged_counts.tsv", header=TRUE, sep="\t", check.names=FALSE)
datatable(data = merged_counts,
          filter="bottom",
          class = 'cell-border stripe',
          width = '110%',
          options = list(pageLength = 10, scrollX = TRUE),
          caption = "Merged counts file")
\`\`\`

&nbsp;

### **RELATIVE ABUNDANCE PLOTS**

\`\`\`{r relative_abundance, echo=FALSE}
library(DT)
relative_abundance <- read.table("STATS/resultados/abundancia_relativa_por_grupo.csv", header=TRUE, sep=",", check.names=FALSE)
datatable(data = relative_abundance,
          filter="bottom",
          class = 'cell-border stripe',
          width = '110%',
          options = list(pageLength = 10, scrollX = TRUE),
          caption = "relative abundance by group")
\`\`\`

&nbsp;

[![](STATS/imagenes/abundancia_relativa_generos_significativos.png)](STATS/imagenes/abundancia_relativa_generos_significativos.png)

---

### **DIVERSITY PLOTS**

\`\`\`{r diversity, echo=FALSE}
library(DT)
diversity <- read.table("STATS/resultados/indices_diversidad_alfa.csv", header=TRUE, sep=",", check.names=FALSE)
datatable(data = diversity,
          filter="bottom",
          class = 'cell-border stripe',
          width = '110%',
          options = list(pageLength = 10, scrollX = TRUE),
          caption = "alpha diversity indices")
\`\`\`


[![](STATS/imagenes/diversidad_alfa.png)](STATS/imagenes/diversidad_alfa.png)

---

### **FINAL TABLE ROBUST RESULTS**

\`\`\`{r robust_results, echo=FALSE}
library(DT)
robust_results <- read.table("STATS/resultados/tabla_final_generos_robustos.csv", header=TRUE, sep=",", check.names=FALSE)
datatable(data = robust_results,
          filter="bottom",
          class = 'cell-border stripe',
          width = '110%',
          options = list(pageLength = 10, scrollX = TRUE),
          caption = "robust results table")
\`\`\`

&nbsp;

### **FOREST PLOTS**
[![](STATS/imagenes/forest_plot_diferencial.png)](STATS/imagenes/forest_plot_diferencial.png)

---

### **HEATMAP PLOTS**

[![](STATS/imagenes/heatmap_generos_significativos.png)](STATS/imagenes/heatmap_generos_significativos.png)

---

</font>

EOF

R --vanilla << CODE
rmarkdown::render("$output_folder/report.Rmd")
CODE

echo "Report generated as $output_folder/report.html"
fi
