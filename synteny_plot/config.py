# -*- coding: utf-8 -*-
"""User configuration loading for command defaults and HTML colors."""

import argparse
import json
import math
from copy import deepcopy
from pathlib import Path


DEFAULT_COLORS = {
    "page_background": "#ffffff",
    "text_color": "#111827",
    "toolbar_background": "rgba(255,255,255,0.96)",
    "toolbar_label": "#374151",
    "toolbar_border": "#e5e7eb",
    "toolbar_button_background": "#f8fafc",
    "toolbar_button_hover": "#eef2ff",
    "canvas_background": "#ffffff",
    "chromosome": "#6AA861",
    "chromosome_odd": "#A7BB89",
    "chromosome_color_palette": [
        "#6AA861", "#A7BB89", "#E6826C", "#F0CD9B",
        "#F5A087", "#A4D3C8", "#7475BD", "#AE002E",
    ],
    "link_forward": "rgba(106, 168, 97, 0.34)",
    "link_reverse": "rgba(156, 163, 175, 0.46)",
    "link_forward_thin": "rgba(106, 168, 97, 0.58)",
    "link_reverse_thin": "rgba(156, 163, 175, 0.68)",
    "inversion_link_color": "rgba(156, 163, 175, 0.62)",
    "scale_tick": "#6b7280",
    "scale_label": "#6b7280",
    "row_label": "#111827",
    "title": "#111827",
    "subtitle": "#4b5563",
    "tooltip_background": "rgba(17, 24, 39, 0.92)",
    "tooltip_text": "#ffffff",
    "color_picker_background": "#ffffff",
    "color_picker_border": "#e5e7eb",
    "color_picker_active_border": "#1d4ed8",
    "default_chromosome_color": "#6AA861",
    "chromosome_color_presets": [
        "#6AA861", "#A7BB89", "#E6826C", "#F0CD9B",
        "#F5A087", "#A4D3C8", "#7475BD", "#AE002E",
    ],
    "sv_colors": {
        "SYN": "#b0b0b0",
        "INV": "#dc2626",
        "FRAG_INV": "#f97316",
        "INV_LIKE": "#007c91",
        "FUSION": "#dc2626",
        "PARTNER_SWITCH": "#bd2828",
        "RECIPROCAL_TRANSLOCATION_LIKE": "#8a4900",
        "TRANS": "#dc2626",
        "INS": "#16a34a",
        "DEL": "#f59e0b",
        "INS_DEL": "#0d9488",
        "OTHER": "#64748b",
    },
    "centromere": {"marker": "#FFD43B", "link": "#BD1264"},
}


CONFIG_TEMPLATE = {
    "parameters": {
        "width": 3500,
        "height": 0,
        "margin_left": None,
        "margin_right": 70,
        "top_y": 150,
        "row_gap": 260,
        "bar_height": 24,
        "gap_ratio": 0.012,
        "curvature": 80.0,
        "link_opacity": 0.58,
        "min_line_width": 0.45,
        "max_line_width": 3.0,
        "wide_ribbon_threshold": 300,
        "centromeres": None,
        "min_chr_len": 3000000,
        # Omit manual diagnostics and the optional explicit ASA admission floor.
        "seed": 0,
        "block": True,
        "block_limit": 10000,
        "block_strategy": "length",
        "max_partners_per_chr": 4,
        "partner_cap_mode": "both",
        "final_noise_filter": True,
        "final_noise_continuity_gap": 5000000,
        "final_noise_borderline_ratio": 1.25,
    },
    "colors": DEFAULT_COLORS,
}


def deep_merge(base, override):
    result = deepcopy(base)
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = deep_merge(result[key], value)
        else:
            result[key] = value
    return result


def _object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate JSON config key: {key}")
        result[key] = value
    return result


def _finite_number(text):
    number = float(text)
    if not math.isfinite(number):
        raise ValueError(f"Config requires finite numbers, got {text}")
    return number


def _check_retired(parameters):
    retired = {"detect_sv", "no_detect_sv", "sv_mode", "min_inv_size",
               "min_gap_size", "min_partner_coverage", "min_fusion_size"}
    found = [key for key in parameters if key in retired or key.startswith(("typed_", "event_"))]
    callers = parameters.get("sv_caller")
    if any(name in ("autokys", "autokys-typed") for name in
           (callers if isinstance(callers, list) else [callers])):
        found.append("sv_caller")
    if parameters.get("sv_caller_file_format") == "autokys-summary":
        found.append("sv_caller_file_format")
    if found:
        raise ValueError("Native SV screening has been removed. Remove obsolete config settings: "
                         + ", ".join(sorted(found))
                         + '. Use "sv_caller": ["syri"] or "sv_caller_file": ["calls.vcf"] '
                           'for external results, or omit SV parameters for synteny only.')


def _validate_parameters(parameters, parser):
    """argparse does not type-check or enforce choices on JSON defaults."""
    actions = {a.dest: a for a in parser._actions if a.option_strings}
    command_only = {"version", "help", "help_all", "config", "write_config_template",
                    "explain_config", "print_effective_config"}
    for key, value in parameters.items():
        if key not in actions or key in command_only:
            raise ValueError(f"Unknown or command-only config parameter: {key}. "
                             "Use argparse destination names such as genomes, min_block or width.")
        action = actions[key]
        name = f"parameters.{key}"
        if value is None and action.default is None:
            continue
        if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
            if type(value) is not bool:
                raise ValueError(f"{name} requires a JSON boolean")
            continue
        multiple = isinstance(action, argparse._AppendAction) or action.nargs in ("+", "*")
        if multiple and (not isinstance(value, list) or (action.nargs == "+" and not value)):
            raise ValueError(f"{name} requires a JSON array")
        normalized = []
        for item in value if multiple else [value]:
            if action.type is int:
                if type(item) is not int:
                    raise ValueError(f"{name} requires an integer")
            elif action.type is float:
                if type(item) not in (int, float):
                    raise ValueError(f"{name} requires a number")
                item = _finite_number(str(item))
            else:
                if not isinstance(item, str) or (not item.strip() and key not in {"title", "turn"}):
                    raise ValueError(f"{name} requires a string value")
                if action.type:
                    item = action.type(item)
            if action.choices is not None and item not in action.choices:
                raise ValueError(f"{name}: invalid choice {item!r}. Choose from "
                                 + ", ".join(map(str, action.choices)))
            normalized.append(item)
        parameters[key] = normalized if multiple else normalized[0]


def load_user_config(path, *, parser=None):
    if not path:
        return {"parameters": {}, "colors": deepcopy(DEFAULT_COLORS), "advanced": {}}

    cfg_path = Path(path).expanduser().resolve()
    data = json.loads(cfg_path.read_text(encoding="utf-8"), object_pairs_hook=_object,
                      parse_constant=_finite_number, parse_float=_finite_number)
    if not isinstance(data, dict):
        raise ValueError(f"Config must be a JSON object: {cfg_path}")
    aliases = {"parameters", "params", "defaults"}
    unknown = data.keys() - aliases - {"colors", "advanced"}
    if unknown:
        raise ValueError("Unknown config field(s): " + ", ".join(sorted(unknown))
                         + ". Put command defaults in parameters.")
    present = aliases.intersection(data)
    if len(present) > 1:
        raise ValueError("Choose only one of parameters, params or defaults")
    for key, value in data.items():
        if not isinstance(value, dict):
            raise ValueError(f"Config field {key!r} must be a JSON object")
    parameters = data[next(iter(present))] if present else {}
    _check_retired(parameters)
    if parser is not None:
        _validate_parameters(parameters, parser)
    overrides = data.get("colors", {})
    for key, value in overrides.items():
        default = DEFAULT_COLORS.get(key)
        if isinstance(default, list):
            valid = isinstance(value, list) and value and all(isinstance(v, str) and v.strip() for v in value)
        elif isinstance(default, dict):
            valid = isinstance(value, dict) and all(isinstance(v, str) and v.strip() for v in value.values())
        else:
            valid = default is None or (isinstance(value, str) and value.strip())
        if not valid:
            raise ValueError(f"Invalid color setting colors.{key}. Check --write-config-template.")
    return {"parameters": parameters, "colors": deep_merge(DEFAULT_COLORS, overrides),
            "advanced": data.get("advanced", {})}


def write_config_template(path):
    cfg_path = Path(path).expanduser().resolve()
    with cfg_path.open("x", encoding="utf-8") as out:
        out.write(json.dumps(CONFIG_TEMPLATE, ensure_ascii=False, indent=2) + "\n")
    return cfg_path
