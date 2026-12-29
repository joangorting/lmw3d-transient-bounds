#!/bin/bash
set -euo pipefail
export SOURCE_DATE_EPOCH=1700000000 TZ=UTC
tectonic --version |grep -Fx 'Tectonic 0.17.0'
for n in 1 2;do
 out="$1/p$n"
 mkdir -p "$out"
 cp paper/*.tex "$out/"
 (
 cd "$out"
 tectonic -C --keep-logs main.tex > transcript 2>&1 || { cat transcript;exit 1; }
 if grep -Ei 'warning:|overfull|underfull|bad box|^!|LaTeX Warning|Package .*Warning' main.log transcript; then exit 1;fi
 grep 'pages,' main.log
 )
done
cmp "$1/p1/main.pdf" "$1/p2/main.pdf"
if test "$2" = check; then cmp paper/main.pdf "$1/p1/main.pdf";fi
echo 'PASS PDF 2/2'
