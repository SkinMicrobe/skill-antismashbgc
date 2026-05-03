#!/bin/bash
cd /home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-2_with_skill
python3 analyze_bgc.py > outputs/analysis_stdout.txt 2>&1
echo "EXIT_CODE: $?" >> outputs/analysis_stdout.txt