import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
old_doc = '''        """Rows for the other tracks' models at this gene, weighed against the reads,
        proteins and each other (other_models.rank): "Better model in AUGUSTUS: skips
        exon 3" (blue dot) when one is clearly better, "Same model in Helixer" (green)
        when they agree, then the rest, "BRAKER: other CDS (2 of 4 introns in reads)"."""'''
new_doc = '''        """Rows for the other tracks' models at this gene that score better than the
        transcript (other_models.rank): "Better model in AUGUSTUS: skips exon 3". Models
        that are the same, worse or a close call are not listed (qian 2026-12-05: many
        tracks made the card crowded)."""'''
a = s.index('''        same = sorted({x.source for x in found if x.same}, key=str.lower)''')
b = s.index('''        differ = [x for x in found if not x.same]''')
assert s.count(old_doc) == 1 and a < b
s = s[:a] + '''        differ = [x for x in found if x.better]''' + s[b + len('''        differ = [x for x in found if not x.same]'''):]
s = s.replace(old_doc, new_doc)
open(p, "w", encoding="utf-8").write(s)
print("ok")
