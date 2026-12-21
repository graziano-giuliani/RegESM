#!/bin/sh
# As the sequential one, with all the exchanged fields written on files
exec "${srcdir:-.}/run_exchange.sh" debug sequential "4 4 -1 0 0" 4 3
