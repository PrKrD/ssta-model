"""Public CMR metadata only. Emit the A inventory to stdout from repository root."""

import json
import subprocess
from pathlib import Path
from urllib.parse import urlencode

from ssta_model.analysis.ecco_plan import select

pilot = json.loads(Path("docs/v04p_ecco_acquisition_manifest.json").read_text())[
    "granules"
]
catalog = {}
for row in pilot:
    key = row["collection"]
    if key in catalog:
        continue
    params = {"short_name": key, "page_size": "500"}
    if "SNAPSHOT" in key:
        params.update(
            {
                "readable_granule_name": "*01T000000*",
                "options[readable_granule_name][pattern]": "true",
            }
        )
    url = "https://cmr.earthdata.nasa.gov/search/granules.umm_json?" + urlencode(params)
    response = json.loads(
        subprocess.check_output(["curl", "-fsS", "--retry", "3", url])
    )
    if response["hits"] != len(response["items"]):
        raise ValueError("Incomplete catalogue")
    catalog[key] = response["items"]
print(json.dumps(select(pilot, catalog), indent=2))
