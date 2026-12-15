"""Transposable element classes and their colours, as in RepeatViewer (its TE landscape
and genome map: the TEtrimmer taxonomy), so a repeat looks the same in both apps.

A RepeatMasker class/family (``LTR/Copia``, ``Ty3_gypsy/OTA/Athila``,
``Class_II/Subclass_2/Helitron``) goes to one category: its most specific known part
wins (``DNA/Helitron`` is a Helitron, not DNA), then a known word inside a part
(``Ty3_gypsy`` → gypsy → LTR)."""

from __future__ import annotations

# RepeatViewer: repeatviewer/backends/blast_genome_plot.py (TE_TYPE_CATEGORIES …)
TE_TYPE_CATEGORIES: dict[str, tuple[str, ...]] = {
    "LTR": ("LTR", "RLC", "RLB", "RLR", "RLE", "RLG", "RLX", "Gypsy", "Copia", "BEL"),
    "LINE": ("LINE", "RIL", "RIT", "RIX", "Penelope"),
    "SINE": ("SINE", "RST", "RSX"),
    "DNA": ("DNA", "TIR", "hAT", "hAT-Ac", "MULE", "MLE", "MuDR", "Tourist", "CACTA",
            "PILE", "POLE", "Stowaway", "TcMar-Stowaway", "PIF", "Harbinger", "Tc1",
            "En-Spm", "EnSpm", "CMC-EnSpm", "PiggyBac", "Mirage", "P-element", "Transib",
            "DTA", "DTH", "DTT", "DTM", "DTC", "DTX", "DTR", "DTE", "Merlin", "DTP", "DTB",
            "polinton", "Academ", "Crypton"),
    "MITE": ("MITE",),
    "Helitron": ("Helitron", "DHH", "DHX", "helitron"),
    "Unknown": ("Unknown", "unknown", "Unspecified", "Unclassified"),
    "simple_repeat": ("Low_complexity", "repeat_region", "Simple_repeat", "Low",
                      "Satellite"),
    "Other_non-LTR": ("Non-LTR", "Retroposon", "nonLTR", "YR"),
}
TE_CATEGORY_COLORS: dict[str, str] = {
    "LTR": "#97d672",
    "LINE": "#d62728",
    "SINE": "#ffbb78",
    "Other_non-LTR": "#17becf",
    "DNA": "#1f77b4",
    "MITE": "#9467bd",
    "Helitron": "#e377c2",
    "Unknown": "#919697",
    "simple_repeat": "#8c564b",
    "Non-TE": "#919697",
}
# retrotransposons, then DNA transposons, then the rest (RepeatViewer's order)
TE_CATEGORY_ORDER: tuple[str, ...] = (
    "LTR", "LINE", "SINE", "Other_non-LTR", "DNA", "MITE", "Helitron", "Unknown",
    "simple_repeat", "Non-TE")

_TO_CATEGORY: dict[str, str] = {}
for _cat, _names in TE_TYPE_CATEGORIES.items():
    for _n in _names:
        _TO_CATEGORY[_n.lower()] = _cat
_RANK = {c: i for i, c in enumerate(TE_CATEGORY_ORDER)}
# the class levels of a path that say nothing about the kind of element
_SKIP = ("class_i", "class_ii", "subclass_1", "subclass_2", "repeat")


def te_category(kind: str) -> str | None:
    """RepeatViewer's TE category of a RepeatMasker class/family, or None when no part
    of it is a known TE type."""
    parts = [p for p in str(kind or "").strip().split("/") if p]
    parts = [p for p in parts if p.lower() not in _SKIP]
    for p in reversed(parts):
        got = _TO_CATEGORY.get(p.lower())
        if got is not None:
            return got
    for p in reversed(parts):
        for word in p.replace("-", "_").split("_"):
            got = _TO_CATEGORY.get(word.lower())
            if got is not None:
                return got
    return None


def te_color(kind: str) -> str | None:
    cat = te_category(kind)
    return TE_CATEGORY_COLORS[cat] if cat is not None else None


def te_rank(category: str | None) -> int:
    """Legend order: retrotransposons, DNA transposons, the rest; unknown last."""
    return _RANK.get(category, len(TE_CATEGORY_ORDER)) if category else len(TE_CATEGORY_ORDER) + 1


# ------------------------------------------------- GFF tracks marked as TEs
# A RepeatMasker .out is always a TE track. Any other GFF / BED track can be marked as
# transposable elements (track right-click › Denote as TEs): its features are
# then coloured by TE class, get the TE colour key, and count in the TE overlap check.
# The choice is kept in the track's settings (saved with a session) and per file.

TE_SETTING = "te"
_REMEMBER_KEY = "te_tracks/files"
# GFF attributes that may name the element's class/family (EDTA: Classification=LTR/Copia)
_CLASS_ATTRS = ("classification", "class", "te_class", "repeat_class", "repeat_family",
                "superfamily", "family", "order", "repeat_type", "subclass",
                "sequence_ontology")
# feature types that are repeats but not transposons
_NOT_TE_TYPES = ("simple_repeat", "low_complexity", "satellite", "microsatellite",
                 "tandem_repeat", "rrna", "trna", "snrna", "scrna", "srprna")


def _settings():
    from PySide6.QtCore import QSettings

    return QSettings()


def _remembered_files() -> list[str]:
    try:
        got = _settings().value(_REMEMBER_KEY, "")
    except Exception:  # noqa: BLE001 - no settings: nothing remembered
        return []
    if isinstance(got, (list, tuple)):
        return [str(x) for x in got if x]
    import json

    try:
        out = json.loads(got) if got else []
    except (TypeError, ValueError):
        return []
    return [str(x) for x in out] if isinstance(out, list) else []


def remember_te_file(path, on: bool) -> None:
    """Keep (or forget) that the file at ``path`` holds TEs, for the next time it opens."""
    import json

    key = str(path)
    files = [f for f in _remembered_files() if f != key]
    if on:
        files.append(key)
    try:
        _settings().setValue(_REMEMBER_KEY, json.dumps(files[-500:]))
    except Exception:  # noqa: BLE001 - only the memory of it is lost
        pass


def can_mark_te(t) -> bool:
    """A feature track (GFF, GTF, BED…) that is not a RepeatMasker .out."""
    return (getattr(t, "kind", None) == "annotation"
            and getattr(t, "format", "") == "annotation"   # not .out, not peaks
            and not getattr(t, "editable", False)      # not the gene editing track
            and getattr(t, "doc", None) is None)


def is_te_track(t) -> bool:
    """A RepeatMasker .out, or a feature track marked as transposable elements."""
    if getattr(t, "format", "") == "repeatmasker":
        return True
    if not can_mark_te(t):
        return False
    settings = getattr(t, "settings", None) or {}
    on = settings.get(TE_SETTING)
    if on is None:                      # not set in this session: as last time
        memo = t.__dict__
        on = memo.get("_te_remembered")
        if on is None:
            on = memo["_te_remembered"] = str(getattr(t, "path", "")) in _remembered_files()
    return bool(on)


def set_te_track(t, on: bool) -> None:
    """Mark a feature track as TEs (or not), in its settings and for its file."""
    t.settings[TE_SETTING] = bool(on)
    t.__dict__.pop("_te_remembered", None)
    t.__dict__.pop("_te_counts", None)
    remember_te_file(getattr(t, "path", ""), bool(on))


def te_kind_of(item) -> str:
    """The class/family of a feature in a track marked as TEs: a GFF attribute naming
    it (Classification=LTR/Copia), else its name or type when that is a known TE type
    (LTR_retrotransposon, Copia-12_AT); non-TE repeats keep their type; the rest is
    "Unknown" (still a TE, of no known class)."""
    info = getattr(item, "info", None) or {}
    low = {str(k).lower(): v for k, v in info.items() if not str(k).startswith("_")}
    for key in _CLASS_ATTRS:
        v = low.get(key)
        if v and te_category(str(v)) not in (None, "simple_repeat"):
            return str(v)
    kind = str(getattr(item, "kind", "") or "")
    k = kind.lower()
    if any(k.startswith(x) for x in _NOT_TE_TYPES):
        return kind
    cat = te_category(kind)
    if cat is not None and cat != "simple_repeat":
        return kind
    name = str(getattr(item, "name", "") or "")
    cat = te_category(name) if name and len(name) < 80 else None
    if cat is not None and cat not in ("simple_repeat", "Unknown"):
        return cat
    return "Unknown"


def te_kinds(ix) -> list[str]:
    """``te_kind_of`` for each item of a ChromIndex (worked out once)."""
    got = getattr(ix, "_te_kinds", None)
    if got is not None and len(got) == len(ix.items):
        return got
    got = [te_kind_of(it) for it in ix.items]
    try:
        ix._te_kinds = got
    except AttributeError:
        pass
    return got


def te_kind_counts(t) -> dict[str, int]:
    """Class/family → features, for a TE track's colour key."""
    if getattr(t, "format", "") == "repeatmasker":
        return getattr(t, "kind_counts", None) or {}
    # Only the sequences already read: a track read one sequence at a time (bigBed,
    # online) would otherwise read every sequence for its key, on the window thread
    # and, online, a download thread per sequence (qian 2026-12-15: scrolling an
    # online RepeatMasker track froze once it was denoted as TEs). The key grows as
    # sequences are read.
    chroms = getattr(t, "_chroms", None) or {}
    read = chroms.loaded() if hasattr(chroms, "loaded") else chroms
    key = (len(read), sum((getattr(t, "_web_ver", None) or {}).values()))
    kept = t.__dict__.get("_te_counts")
    if kept is not None and kept[0] == key:
        return kept[1]
    got = {}
    for ix in list(read.values()):
        for k in te_kinds(ix):
            got[k] = got.get(k, 0) + 1
    t.__dict__["_te_counts"] = (key, got)
    return got
