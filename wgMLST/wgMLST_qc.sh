#!/bin/bash --noprofile
THIS=$( realpath $( dirname $0 ) )
source $THIS/../bash_common.sh
if [ $# -ne 4 ]; then
  echo "Find target pairs whose wgMLST distances are missing in MongoDB"
  echo "#1: taxgroup name"
  echo "#2: match_min (e.g., 2150 for Listeria)"
  echo "#3: mismatch_max (e.g., 100 for Listeria)"
  echo "#4: output file"
  exit 1
fi
TG=$1
MATCH_MIN=$2
MISMATCH_MAX=$3
OUT=$4


check_var $MONGO


META=$( ls -t /am/ftp-pathogen/Results/$TG/PDG*/Metadata/PDG*.metadata.tsv | head -1 )
if [ -z $META ]; then
  error "No metadata file"
fi

declare -l GENUS=$TG


TMP=$( mktemp )
comment $TMP


super_section "MongoDB: genomes"
mongoexport  -d wgmlst  -c genomes  -o $TMP.genomes --quiet  mongodb://$MONGO
echo -e "#genome\tgenus\tname"                                                                                                                                                     >  $TMP.genomes.tsv
sed 's/^{"_id":{"$oid":"\(.*\)"},"genus":"\(.*\)","name":"\(.*\)"}$/\1\t\2\t\3/1' $TMP.genomes | sed 's/^{"_id":{"$oid":"\(.*\)"},"name":"\(.*\)","genus":"\(.*\)"}$/\1\t\3\t\2/1' >> $TMP.genomes.tsv

#tsv_group $TMP.genomes.tsv  -by genus  -count count  -qc > genus.tsv

super_section "$META: targets"
awk -F '\t' 'NR > 1 {print $43};' $META | sort > $TMP.targets.list
echo "#name"          >  $TMP.targets.tsv
cat $TMP.targets.list >> $TMP.targets.tsv
$THIS/../tsv/tsv_expand.sh $TMP.targets.tsv $TMP.genomes.tsv ''

super_section "MongoDB: genomes.alleles.$GENUS"
mongoexport  -d wgmlst  -c genomes.alleles.$GENUS  -f genome_id,allele_id  --type csv  -o $TMP.genomes.alleles  --quiet  mongodb://$MONGO
echo -e "#genome\tallele"                                                     >  $TMP.genomes.alleles.tsv
sed '1d; s/^ObjectId(\(.*\)),ObjectId(\(.*\))$/\1\t\2/1' $TMP.genomes.alleles >> $TMP.genomes.alleles.tsv

super_section "MongoDB: genomes.pairwise.distance.$GENUS"
mongoexport  -d wgmlst  -c genomes.pairwise.distance.$GENUS  -f genome,match,mismatch  --type csv  -o $TMP.genomes.pairwise.distance  --quiet  mongodb://$MONGO
echo -e "#genome1\tgenome2\tmatch\tmismatch"                                                                              >  $TMP.genomes.pairwise.distance.tsv
sed '1d; s/^"{""u"":""\(.*\)"",""v"":""\(.*\)""}",\([0-9]*\),\([0-9]*\)$/\1\t\2\t\3\t\4/1' $TMP.genomes.pairwise.distance >> $TMP.genomes.pairwise.distance.tsv
$THIS/../checkPairs $TMP.genomes.pairwise.distance.tsv 1 2 -tsv -qc

super_section "wgMLST_qc"
$THIS/wgMLST_qc $GENUS $TMP.targets.tsv $TMP.genomes.alleles.tsv $MATCH_MIN $TMP.pairs.tsv  -threads 15
  # Time: 65 min. for listeria
$THIS/../checkPairs $TMP.pairs.tsv 1 2 -tsv -qc

super_section "Find missing"
$THIS/../tsv/tsv_expand.sh $TMP.pairs.tsv $TMP.genomes.pairwise.distance.tsv '-remove'
$THIS/../tsv/tsv_awk.sh $TMP.pairs.tsv '$4 <= '$MISMATCH_MAX > $OUT 


rm $TMP*

