#!/bin/sh
set -eu
python3 survey.py
node test.mjs
for site in 1 2 3 4
do
  node control.mjs "$site" .1 3 20 1
  node control.mjs "$site" .05 3 20 1
  node control.mjs "$site" .1 1 20 1
  node control.mjs "$site" .1 5 20 1
  node control.mjs "$site" .1 3 10 1
  node control.mjs "$site" .1 3 40 1
  node control.mjs "$site" .025 3 20 0
done
node holdout.mjs
