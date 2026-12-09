#!/usr/bin/env python3
"""Print one value from a YAML config, for use in the M1 bash workflows.

Usage:
    python3 yaml_get.py CONFIG.yaml SECTION.key            # scalar -> printed as-is
    python3 yaml_get.py CONFIG.yaml SECTION.list_key       # list   -> one item per line
    python3 yaml_get.py CONFIG.yaml SECTION.key --default X

Exits with status 1 (and a message on stderr) if the key is missing and no default is given,
so a typo in a config fails loudly instead of running with an empty path.
Requires PyYAML.
"""
import sys

import yaml


def main() -> int:
    args = sys.argv[1:]
    default = None
    if "--default" in args:
        i = args.index("--default")
        default = args[i + 1]
        args = args[:i] + args[i + 2:]
    if len(args) != 2:
        sys.stderr.write(__doc__)
        return 2
    path, key = args
    with open(path) as fh:
        node = yaml.safe_load(fh)
    for part in key.split("."):
        if isinstance(node, dict) and part in node and node[part] is not None:
            node = node[part]
        else:
            if default is not None:
                print(default)
                return 0
            sys.stderr.write(f"Config key '{key}' not found in {path}\n")
            return 1
    if isinstance(node, list):
        for item in node:
            print(item)
    elif isinstance(node, bool):
        print("true" if node else "false")
    else:
        print(node)
    return 0


if __name__ == "__main__":
    sys.exit(main())
