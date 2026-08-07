#!/bin/bash

conda activate pav
singularity run --bind "$(pwd):$(pwd)" pav_latest.sif  -c 32
