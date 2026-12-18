#!/bin/bash --noprofile
THIS=$( dirname $0 )
source $THIS/bash_common.sh
if [ $# -ne 1 ]; then
  echo "Display threads for a PID"
  echo "#1: PID"
  exit 1
fi
PID=$1

ps -p $PID -L -o tid,psr,pcpu,comm | cat -n
