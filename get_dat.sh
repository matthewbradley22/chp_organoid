#!/usr/bin/env bash

#Pull all quant.sf files from salmon to import to DESeq2
rsync -am --include='quant.sf' --include='*/' --exclude='*' \
"mb223@kebnekaise.hpc2n.umu.se:/proj/nobackup/overby/DataDelivery_2025-09-09_10-21-41_ngisthlm01807_download/files/P36006/01-RNA-Results/star_salmon/"  ./data/
