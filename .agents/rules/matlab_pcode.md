# MATLAB P-Code Override Rule
When modifying MATLAB `.m` source files, ALWAYS check if a corresponding `.p` (P-code compiled binary) file exists in the same directory.
If a `.p` file exists for a script or function you just edited, you MUST delete the `.p` file immediately. Otherwise, MATLAB will silently execute the outdated binary and ignore the source code changes.
