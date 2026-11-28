import platform
from importlib.metadata import version

import pandas as pd

snake = snakemake  # noqa: F821  (injected by snakemake script: directive)

packages = list(snake.params["packages"])
pd.DataFrame(
    {
        "package": ["python", *packages],
        "version": [platform.python_version(), *(version(p) for p in packages)],
    }
).to_csv(snake.output[0], sep="\t", index=False)
