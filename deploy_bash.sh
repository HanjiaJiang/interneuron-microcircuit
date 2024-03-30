#!/bin/bash

echo "workflow?"
read workflow

mkdir -p $workflow

if [ -f bash/$workflow ]; then
  rsync -a bash/single.sh bash/$workflow $workflow
fi

echo "deploy_bash.sh done!"
