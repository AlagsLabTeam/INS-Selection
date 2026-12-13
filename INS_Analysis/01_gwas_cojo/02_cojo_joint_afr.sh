#!/usr/bin/env bash
# Description
#   GCTA-COJO per trait (African-ancestry GWAS of T1D, T2D, HbA1c and random glucose) against the All of Us
#   African-ancestry LD reference (--diff-freq 0.2):
#     joint:        rs3842753 + rs3842752
#     sensitivity:  joint rs689 + rs3842752   (rs689 and rs3842753 are never in the same model)
#   Stepwise selection (--cojo-slct, P < 5e-8, 1,000 kb window) for T1D.
#
# Inputs
#   ~/cojo_afr/cojo_prep_afr/{trait}.ma          harmonised GWAS summary statistics
#   ~/cojo_afr/ldref/ref_ins_afr.{bed,bim,fam}   LD reference
#
# Outputs
#   ~/cojo_afr/out/{trait}.{joint,joint689}.jma.cojo
#   ~/cojo_afr/out/T1D.slct.jma.cojo
set -uo pipefail
export PATH="$HOME/bin:$PATH"
REF=~/cojo_afr/ldref/ref_ins_afr; MA=~/cojo_afr/cojo_prep_afr; O=~/cojo_afr/out
mkdir -p $O && cd $O
K753=chr11:2159830:T:G; K752=chr11:2159843:G:A; K689=chr11:2160994:A:T
printf "%s\n" $K753 $K752 > joint.txt
printf "%s\n" $K689 $K752 > joint689.txt
G="gcta64 --bfile $REF --diff-freq 0.2 --thread-num 4"
for T in T1D T2D HbA1c Glucose; do
  $G --cojo-file $MA/$T.ma --extract joint.txt    --cojo-joint --out $T.joint    > /dev/null 2>&1
  $G --cojo-file $MA/$T.ma --extract joint689.txt --cojo-joint --out $T.joint689 > /dev/null 2>&1
  if [ $T = T1D ]; then
    $G --cojo-file $MA/$T.ma --cojo-slct --cojo-p 5e-8 --cojo-wind 1000 --out $T.slct > /dev/null 2>&1
  fi
done
