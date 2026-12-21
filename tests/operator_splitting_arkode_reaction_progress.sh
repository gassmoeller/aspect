#!/bin/bash
set -o pipefail

# Keep the plugin name independent of the build mode.
"$(dirname "$0")/cmake/default" "$@" | perl -0777 -pe '
  s/^(Loading shared library <.*)\.(debug|release)\.so>$/${1}.so>/mg;
  s/\n+\z/\n/;
'
