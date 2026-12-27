"""Select exact V04-P family members, never access payload URLs."""

import re
from datetime import date


def select(pilot, catalog):
    dates = [
        date(2008 + (n + 1) // 12, (n + 1) % 12 + 1, 1).isoformat() for n in range(61)
    ]
    local = {r["name"]: r["local_verification"]["sha256"] for r in pilot}
    result = {
        "authorized_download": False,
        "start": dates[0],
        "end_exclusive": dates[-1],
        "collections": {},
    }
    for key, items in catalog.items():
        template = next(r for r in pilot if r["collection"] == key)
        index = {x["umm"]["GranuleUR"]: x for x in items}
        if len(index) != len(items):
            raise ValueError("Duplicate granule")
        times = (
            dates if "SNAPSHOT" in key else dates[:-1] if "MONTHLY" in key else [None]
        )
        rows = []
        expected = [
            f"{year}-{month:02}" for year in range(1992, 2018) for month in range(1, 13)
        ]
        if "SNAPSHOT" in key:
            expected = expected[1:]
        if times != [None] and set(index) != {
            template["name"].replace("2008-02", month) for month in expected
        }:
            raise ValueError(f"Unexpected record coverage: {key}")
        for time in times:
            name = (
                re.sub("2008-02", time[:7], template["name"])
                if time
                else template["name"]
            )
            item = index[name]
            u = item["umm"]
            (file,) = [
                f
                for f in u["DataGranule"]["ArchiveAndDistributionInformation"]
                if f["Name"] == name + ".nc"
            ]
            url = template["urls"][0].replace(template["name"], name)
            if not any(x["URL"] == url for x in u["RelatedUrls"]):
                raise ValueError(url)
            if not file.get("Checksum") and name not in local:
                raise ValueError("Missing recovery checksum")
            rows.append(
                dict(
                    name=name,
                    id=item["meta"]["concept-id"],
                    revision=item["meta"]["revision-id"],
                    bytes=file["SizeInBytes"],
                    checksum=file.get("Checksum"),
                    url=url,
                    reuse_sha256=local.get(name),
                )
            )
        result["collections"][key] = dict(
            source=template["collection_url"],
            pilot_variables=list(template["local_verification"]["variables"]),
            granules=rows,
        )
    return result
