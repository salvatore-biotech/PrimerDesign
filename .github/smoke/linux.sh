#!/bin/bash
# Opens the app, pastes a sequence, designs primers and takes a screenshot.
# usage: xvfb-run -s "-screen 0 1400x900x24" linux.sh APP OUT.png
set -eu
here=$(dirname "$(realpath "$0")")
"$1" & app=$!
window=$(timeout 60 xdotool search --sync --onlyvisible --name '^PrimerDesign$' | head -1)
sleep 5
xdotool windowfocus --sync "$window"
xdotool key Tab
xclip -selection clipboard -i "$here/template.fa"
xdotool key ctrl+v
sleep 1
xdotool key Tab Return
sleep 8
import -window root "$2"
kill -0 $app
kill $app
