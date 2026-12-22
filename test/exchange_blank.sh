#!/bin/sh
# Concurrent, with the ocean in tiles of 4 x 11: 14 tiles with sea, 7 on
# each of the 2 ocean processors, and 2 tiles of land left out (blank
# tiles of pkg/exch2 in MITgcm)
FAKE_OCN_TILE="4 11"
export FAKE_OCN_TILE
exec "${srcdir:-.}/run_exchange.sh" blank concurrent "2 2 -1 0 0" 4 1
