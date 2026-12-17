#!/bin/bash
head -1 otu.txt | cat > test.txt
grep -v 'OUT_ID' otu.txt| cat > test2.txt
sed 's/ (class)//g' <test2.txt \
 | sed 's/k__Bacteria;p__Armatimonadetes;.*$/k__Bacteria;p__Armatimonadetes/' \
 | sed 's/k__Archaea;p__Thaumarchaeota;.*$/k__Archaea;p__Thaumarchaeota/' \
 | sed 's/k__Bacteria;p__Latescibacteria;.*$/k__Bacteria;p__Latescibacteria/' \
 | sed 's/k__Bacteria;p__candidate_division_WPS_1;.*$/k__Bacteria;p__candidate_division_WPS_1/' \
 | sed 's/k__Bacteria;p__Acidobacteria;.*$/k__Bacteria;p__Acidobacteria/' \
 | sed 's/k__Bacteria;p__Verrucomicrobia;c__Spartobacteria;.*$/k__Bacteria;p__Verrucomicrobia;c__Spartobacteria/' \
 | sed 's/k__Bacteria;p__Verrucomicrobia;c__Subdivision3;.*$/k__Bacteria;p__Verrucomicrobia;c__Subdivision3/' \
 | sed 's/k__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Alphaproteobacteria_incertae_sedis;.*$/k__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Alphaproteobacteria_incertae_sedis/' \
 | sed 's/k__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhodospirillales;.*$/k__Bacteria;p__Proteobacteria;c__Alphaproteobacteria;o__Rhodospirillales;f__Rhodospirillaceae;g__Reyranella/' \
 | sed 's/(\([a-zA-Z0-9\]*\))/\1/' \
 | sed 's/__/XXX/g' \
 | sed 's/_//g' \
 | sed 's/-//g' | sed 's/ //g' \
 | sed 's/XXX/__/g' \
 | sed 's/s__.*$//' \
 | sed 's/k__\([a-zA-Z0-9\]*\)$/k__\1;p__\1KI;c__\1KI;o__\1KI;f__\1KI;g__\1KI/' \
 | sed 's/p__\([a-zA-Z0-9\]*\)$/p__\1;c__\1PH;o__\1PH;f__\1PH;g__\1PH/' \
 | sed 's/c__\([a-zA-Z0-9\]*\)$/c__\1;o__\1CL;f__\1CL;g__\1CL/' \
 | sed 's/o__\([a-zA-Z0-9\]*\)$/o__\1;f__\1OR;g__\1OR/' \
 | sed 's/f__\([a-zA-Z0-9\]*\)$/f__\1;g__\1FA/' \
 | sed 's/;$//' \
 | grep -v 'hloropla' \
 | cat > test3.txt 
 cat test.txt test3.txt > otu_table_fixed.txt
