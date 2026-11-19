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
