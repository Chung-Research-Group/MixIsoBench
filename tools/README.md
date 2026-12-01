# Tools

## render_catalog.py

`render_catalog.py` writes the two model indexes from the workflow table `src/mixture_isotherms/data/workflows.csv`:

| Output | Part that the script writes |
| --- | --- |
| `README.md` | The text between `<!-- model-index:start -->` and `<!-- model-index:end -->`: the table of the model families and the line on the attributes across families. Also the sentence above it with the numbers of workflows, models and families. |
| `docs/workflows.md` | The full file: the models of each family with their source papers and workflow IDs, and the attributes across families. |

The script uses only the Python standard library. It does not write the figures in `docs/assets/`. It only links to them.

From the repository root, run the script after you change `workflows.csv`:

```sh
python tools/render_catalog.py
```

Commit the changed `README.md` and `docs/workflows.md` together with the CSV.

To check that the two files agree with the CSV, add `--check`:

```sh
python tools/render_catalog.py --check
```

With `--check`, the script writes no file. It stops with exit code 1 and the message `Regenerate <file> with render_catalog.py` if a file is different from the output. The test suite runs this check (`tests/test_registry.py`).
