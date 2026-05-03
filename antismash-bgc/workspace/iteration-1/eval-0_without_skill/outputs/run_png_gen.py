#!/usr/bin/env python3
"""Generate PNG files as binary output from a Python script that we can run."""
import os, sys

# Change to output directory
os.chdir('/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs')

# Import the PNG generation logic from gen_png_stdlib.py
exec(open('gen_png_stdlib.py').read())
