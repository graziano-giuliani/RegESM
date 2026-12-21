#!/bin/sh
# The models run one after the other on the same processors
exec "${srcdir:-.}/run_exchange.sh" sequential sequential "4 4 -1 0 0" 4 0
