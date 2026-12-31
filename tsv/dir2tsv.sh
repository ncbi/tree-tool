#!/bin/bash --noprofile
THIS=$( dirname $0 )
source $THIS/../bash_common.sh
if [ $# -ne 4 ]; then
  echo "Combine all .tsv-files of a directory into one .tsv-file"
  echo "#1: directory with tab-delimited files"
  echo "#2: file with common header line if it is missing in files | ''"
  echo "#3: column name for file names | ''"
  echo "#4: #1 is large (0/1)"
  exit 1
fi
D=$1
H=$2
C="$3"
LARGE=$4


F=$( ls $D | head -1 || true )
if [ -z "$F" ]; then
  error "Directory $D is empty"
fi
if [ ! -s $D/$F ]; then
  error "$D/$F is empty"
fi


TMP=$( mktemp )


if [ $LARGE -eq 1 ]; then
  mkdir $TMP.dir
  $THIS/../trav $D -step 1 "$0 $1/%f $2 %Q$3%Q 0 1> $TMP.dir/%f 2> /dev/null"
  ls $TMP.dir/* > $TMP.list
  $THIS/tsv_cat $TMP.list ""
else
  N=1
  ADD_NAME=""
  if [ "$H" ]; then
    cp $H $TMP
  else
    head -1 $D/$F > $TMP
    N=2
  fi
  head -1 $TMP | grep -s '^#' > /dev/null || printf '#'
  if [ "$C" ]; then
    head -1 $TMP | sed 's/^#//1' | sed 's/^/'"$C"'\t/1'
    ADD_NAME="| sed 's/^/'%f'\t/1'"
  else
    head -1 $TMP
  fi  
  $THIS/../trav $D "tail -n +$N %d/%f $ADD_NAME" 
fi


rm -r $TMP
