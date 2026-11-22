#!/bin/bash
# Weakly damped l = 4 modes of spherical N1 (frozen 1601 donor, 8 rays): base and package, 201/401/801.
cd "$(dirname "$0")"
for parts in F,F,F,F T,T,T,T; do
  label=$([[ $parts == F,F,F,F ]] && echo wbase || echo wpack)
  for row in 'f4 2.4863472506778 1.0401718585582e-7' 'p4 4.8580899212022 1.2290729140402e-8'; do
    read -r mode re im <<< "$row"
    for p in 201 401 801; do
      PARTS=$parts bash run-case.sh lane-driver5 $label-$mode-$p ilsphere root J 1601 $p -1. $re $im || true
    done
  done
done
