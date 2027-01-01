#!/bin/sh
set -eu
cd "$(dirname "$0")"
ij=${1:?Supply the path to Fiji jars/ij-1.xx.jar}
classes=$(mktemp -d)
javac -encoding UTF-8 --release 11 -classpath "$ij" -d "$classes" Glomerulus_Editor.java
jar cf Glomerulus_Editor.jar plugins.config -C "$classes" .
