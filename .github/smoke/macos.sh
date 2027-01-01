#!/bin/bash
# usage: macos.sh PrimerDesign.app OUT.png
set -eu
here=$(dirname "$0")
open "$1"
sleep 15
pbcopy < "$here/template.fa"
osascript -e 'tell application "PrimerDesign" to activate' -e 'delay 2' \
  -e 'tell application "System Events"' -e 'key code 48' -e 'delay 1' \
  -e 'keystroke "v" using command down' -e 'delay 1' -e 'key code 48' -e 'delay 1' -e 'key code 36' \
  -e 'end tell' || echo "::warning::keyboard control refused"
sleep 8
screencapture -x "$2"
pgrep -f PrimerDesign.app/Contents/MacOS
