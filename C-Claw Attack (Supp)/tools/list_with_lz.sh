#!/bin/sh
# usage: list_with_lz.sh NAME p s ja jb special|generic B,X [B,X ...]
NAME=$1; P=$2; S=$3; JA=$4; JB=$5; KIND=$6; shift 6
sh tools/lzinfo.sh "$P" "$S"
python3 -u tools/list_builds.py "$NAME" "$P" "$S" "$JA" "$JB" "$KIND" "$@"
