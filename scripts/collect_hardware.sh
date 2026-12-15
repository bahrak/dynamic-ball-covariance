#!/usr/bin/env bash
set -e
echo '=== uname ==='; uname -a
echo '=== lscpu ==='; lscpu
echo '=== memory ==='; free -h
echo '=== compiler ==='; c++ --version | head -n 2
echo '=== cmake ==='; cmake --version | head -n 1
