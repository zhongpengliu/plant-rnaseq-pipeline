from . import dataio

def collect_map(table, pathway, mapping):
    out = {}
    for name, spec in mapping.items():
        out[name] = dataio.aggregate(
            table, pathway, name, spec["kos"],
            include=spec.get("include"), exclude=spec.get("exclude"),
        )
    return out


def collect_pairs(table, pathway, pairs):
    """pairs: list of (name, spec)."""
    out = {}
    for name, spec in pairs:
        out[name] = dataio.aggregate(
            table, pathway, name, spec["kos"],
            include=spec.get("include"), exclude=spec.get("exclude"),
        )
    return out


def has_mixed(statuses):
    return any(s.mixed_sig and s.colored for s in statuses.values())
