#!/bin/sh
# The models run together, each on its processors; with debug output
exec "${srcdir:-.}/run_exchange.sh" concurrent concurrent "2 4 -1 0 0" 6 1
