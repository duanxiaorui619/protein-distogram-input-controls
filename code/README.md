# Historical source directory

For the current paper run the [validation workflow](../validation/README.md). Its training, scoring and statistical scripts live together under validation/.

This directory preserves earlier software. The public entry points are [the scalar replay](replay/run_all.py), [the CPU model check](replay/run_models.py) and [the historical document inventory](replay/run_documents.py). See [commands and expected outputs](../docs/REPRODUCE.md).

The training, evaluation, decoder, statistics, model, q6 and archive sources describe individual stages of the older pipeline. Files under replay/development/ were used to assemble an earlier packet. Their paths, private intermediate inputs and directory conventions are historical. They are outside the public replay and running them in sequence will not recreate that packet. For historical inputs available here see [the data dictionary](../docs/DATA_DICTIONARY.md).
