"""Test-only stand-in for PyYAML (the workstation test Python has none): safe_load of a conda environment file
(top-level keys, `- item` lists, `#` comments). Used only by test_lock_aged.sh; on CSC the real PyYAML is used."""


def safe_load(f):
    text = f.read() if hasattr(f, "read") else f
    out, key = {}, None
    for raw in text.splitlines():
        line = raw.split(" #")[0].rstrip() if not raw.lstrip().startswith("#") else ""
        if not line.strip():
            continue
        if not line.startswith(" ") and ":" in line:
            key, val = line.split(":", 1)
            val = val.strip()
            out[key] = val if val else []
        elif line.strip().startswith("- ") and key is not None:
            out[key].append(line.strip()[2:].strip())
    return out
