#!/bin/zsh
set -eu

repo=$1
stage=$2
phase=$3
evidence=$repo/records/qnm/il_jet_order_evidence
lock_script=$repo/records/qnm/il_block_lu_impl_evidence/locked.zsh

case $phase in
  parity|f4|map) ;;
  *) exit 2 ;;
esac

cd "$stage"
for background in n1 mpa1; do
  zsh "$lock_script" "il-jet-$phase-$background" 2.0 "$evidence/$phase-$background.log" \
    "$stage/il_jet_order" "$evidence/$background.nml" "$phase"
done
