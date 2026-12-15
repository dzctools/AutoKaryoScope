"""Self-contained, lazy offline sequence-coordinate view (not chromosome structure).

Only the view consumes candidate / annotation / PAF records; it generates no
sequence, orthology, similarity measurements, or biological spatial coordinates.
The caller still owns data validation and local candidate shard loading.
"""

import base64
import json
from functools import lru_cache
from importlib.resources import files


@lru_cache(maxsize=1)
def components():
    """Return markup and script, including a non-executable vendored JS payload.

    Package ``assets/centromere_3d/*`` in wheels/sdists. Generated HTML needs no
    sibling library files, CDN, module fetch, or extra packaging API. Existing
    candidate JS shards remain next to the HTML, exactly as in the 2D viewer.
    """
    root = files("synteny_plot").joinpath("assets", "centromere_3d")
    vendor = base64.b64encode(root.joinpath("vendor.bundle.js").read_bytes()).decode("ascii")
    markup = root.joinpath("view.html").read_text(encoding="utf-8")
    script = root.joinpath("view.js").read_text(encoding="utf-8")
    licenses = {name: root.joinpath("LICENSE." + name).read_text(encoding="utf-8")
                for name in ("three", "lucide")}
    license_json = json.dumps(licenses, ensure_ascii=True).replace("<", "\\u003c")
    return (markup.replace("@@VENDOR_3D@@", vendor) +
            '<script type="application/json" id="three-licenses">' + license_json + '</script>', script)
