#!/bin/bash
for e in ghist hovernet hexsift; do
  echo ENV $e
  /home/bzhang/miniforge3/envs/$e/bin/python -c 'import timm; print(timm.__version__)' 2>/dev/null || echo no
done
