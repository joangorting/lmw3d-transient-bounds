#!/bin/bash
set -eu
flags=(-std=c++20 -Wall -Wextra -Werror -fno-fast-math -ffp-model=strict -ffp-contract=off -frounding-math)
clang++ "${flags[@]}" -O3 check.cpp -o "$1/fast"
clang++ "${flags[@]}" -O2 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer check.cpp -o "$1/san"
