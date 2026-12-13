import cairosvg, json, os
# Rich, finished macOS-style icons. Art coords: 1024 canvas, tile 100..924.
def tile(defs, body, top, bot, small=False):
    return f'''<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 1024 1024" width="1024" height="1024">
<defs>
<linearGradient id="bg" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{top}"/><stop offset="1" stop-color="{bot}"/></linearGradient>
<linearGradient id="sheen" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#fff" stop-opacity="0.22"/><stop offset="0.5" stop-color="#fff" stop-opacity="0"/></linearGradient>
<filter id="tileshadow" x="-10%" y="-10%" width="120%" height="125%"><feDropShadow dx="0" dy="12" stdDeviation="14" flood-color="#000" flood-opacity="0.30"/></filter>
<filter id="soft" x="-20%" y="-20%" width="140%" height="160%"><feDropShadow dx="0" dy="14" stdDeviation="16" flood-color="#0b1a33" flood-opacity="0.35"/></filter>
<filter id="softs" x="-20%" y="-20%" width="140%" height="160%"><feDropShadow dx="0" dy="6" stdDeviation="7" flood-color="#0b1a33" flood-opacity="0.30"/></filter>
<clipPath id="tc"><rect x="100" y="100" width="824" height="824" rx="185"/></clipPath>
{defs}</defs>
<rect x="100" y="100" width="824" height="824" rx="185" fill="url(#bg)" filter="url(#tileshadow)"/>
<g clip-path="url(#tc)">{body}
<rect x="100" y="100" width="824" height="824" rx="185" fill="url(#sheen)"/></g>
<rect x="101.5" y="101.5" width="821" height="821" rx="183.5" fill="none" stroke="#fff" stroke-opacity="0.25" stroke-width="3"/>
</svg>'''

GB = '''<linearGradient id="exb" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#5b93e6"/><stop offset="1" stop-color="#2459b8"/></linearGradient>
<linearGradient id="exa" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#ffc25a"/><stop offset="1" stop-color="#f08a12"/></linearGradient>
<linearGradient id="card" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#e9eef6"/></linearGradient>
<linearGradient id="cov" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#8fb4ea"/><stop offset="1" stop-color="#8fb4ea" stop-opacity="0.15"/></linearGradient>'''

def S1(small):
    # Layered track cards: three stacked slabs, the front one holds a gene with an amber exon being edited
    back = ('<rect x="230" y="250" width="564" height="150" rx="40" fill="#ffffff" fill-opacity="0.22" filter="url(#softs)"/>'
            '<rect x="200" y="350" width="624" height="160" rx="42" fill="#ffffff" fill-opacity="0.42" filter="url(#softs)"/>')
    if small:
        back = '<rect x="200" y="300" width="624" height="170" rx="44" fill="#ffffff" fill-opacity="0.38"/>'
    front = ('<rect x="160" y="470" width="704" height="300" rx="56" fill="url(#card)" filter="url(#soft)"/>'
             f'<line x1="220" y1="620" x2="804" y2="620" stroke="#9db3d3" stroke-width="{20 if small else 12}" stroke-linecap="round"/>'
             '<rect x="230" y="568" width="130" height="104" rx="22" fill="url(#exb)"/>'
             '<rect x="430" y="556" width="170" height="128" rx="24" fill="url(#exa)"/>'
             '<rect x="670" y="568" width="120" height="104" rx="22" fill="url(#exb)"/>')
    if not small:
        front += ('<rect x="430" y="556" width="170" height="40" rx="20" fill="#fff" fill-opacity="0.28"/>'
                  '<path d="M612 532 V708" stroke="#16233b" stroke-width="14" stroke-linecap="round"/>'
                  '<path d="M592 532 H632 M592 708 H632" stroke="#16233b" stroke-width="12" stroke-linecap="round"/>')
        back += ('<rect x="300" y="300" width="200" height="22" rx="11" fill="#fff" fill-opacity="0.5"/><rect x="530" y="300" width="190" height="22" rx="11" fill="#fff" fill-opacity="0.5"/>'
                 '<rect x="250" y="400" width="240" height="24" rx="12" fill="#fff" fill-opacity="0.6"/><rect x="520" y="400" width="250" height="24" rx="12" fill="#fff" fill-opacity="0.6"/>')
    return tile(GB, back+front, "#3f7be0", "#163c86", small)

def S2(small):
    # Window over a locus: floating white window with coverage hill, gene and an amber selection band
    w = ('<rect x="170" y="230" width="684" height="560" rx="64" fill="url(#card)" filter="url(#soft)"/>'
         '<path d="M170 294 a64 64 0 0 1 64 -64 h556 a64 64 0 0 1 64 64 v34 h-684 z" fill="#dce5f2"/>')
    if not small:
        w += ''.join(f'<circle cx="{x}" cy="282" r="15" fill="{c}"/>' for x,c in [(236,"#ef6b5b"),(284,"#f5b83d"),(332,"#5cc07a")])
    sel = '<rect x="430" y="328" width="170" height="462" fill="#f5a623" fill-opacity="0.22"/><rect x="430" y="328" width="8" height="462" fill="#f08a12"/><rect x="592" y="328" width="8" height="462" fill="#f08a12"/>'
    hill = '' if small else '<path d="M210 560 C290 520 330 420 400 430 S500 380 540 400 S650 470 700 450 S780 500 814 560 Z" fill="url(#cov)"/>'
    gene = (f'<line x1="214" y1="660" x2="810" y2="660" stroke="#8ea6c8" stroke-width="{22 if small else 12}" stroke-linecap="round"/>'
            '<rect x="230" y="612" width="120" height="96" rx="20" fill="url(#exb)"/>'
            '<rect x="450" y="604" width="130" height="112" rx="22" fill="url(#exa)"/>'
            '<rect x="680" y="612" width="110" height="96" rx="20" fill="url(#exb)"/>')
    return tile(GB, w+sel+hill+gene, "#2f6fd6", "#12306e", small)

def S3(small):
    # Caret between two glossy exons on a light tile, intron arc above
    arc = f'<path d="M360 560 Q512 {360 if not small else 400} 664 560" fill="none" stroke="#8aa9d6" stroke-width="{34 if small else 22}" stroke-linecap="round"/>'
    ex = ('<rect x="150" y="500" width="250" height="180" rx="44" fill="url(#exb)" filter="url(#softs)"/>'
          '<rect x="624" y="500" width="250" height="180" rx="44" fill="url(#exb)" filter="url(#softs)"/>')
    if not small:
        ex += ('<rect x="150" y="500" width="250" height="62" rx="31" fill="#fff" fill-opacity="0.25"/>'
               '<rect x="624" y="500" width="250" height="62" rx="31" fill="#fff" fill-opacity="0.25"/>')
    caret = (f'<rect x="{494 if small else 498}" y="330" width="{36 if small else 28}" height="470" rx="14" fill="url(#exa)" filter="url(#softs)"/>'
             f'<rect x="440" y="318" width="144" height="{36 if small else 28}" rx="14" fill="url(#exa)"/>'
             f'<rect x="440" y="{776 if small else 784}" width="144" height="{36 if small else 28}" rx="14" fill="url(#exa)"/>')
    return tile(GB, arc+ex+caret, "#ffffff", "#e3eaf5", small)

def S4(small):
    # E built from three glossy track bars with a spine, middle bar amber (the track being edited)
    bars = ('<rect x="250" y="230" width="524" height="150" rx="44" fill="url(#card)" filter="url(#softs)"/>'
            '<rect x="250" y="437" width="400" height="150" rx="44" fill="url(#exa)" filter="url(#softs)"/>'
            '<rect x="250" y="644" width="524" height="150" rx="44" fill="url(#card)" filter="url(#softs)"/>'
            '<rect x="250" y="230" width="150" height="564" rx="44" fill="url(#card)"/>')
    if not small:
        bars += ('<rect x="440" y="290" width="150" height="30" rx="15" fill="#2459b8" fill-opacity="0.85"/><rect x="610" y="290" width="120" height="30" rx="15" fill="#2459b8" fill-opacity="0.85"/>'
                 '<rect x="440" y="704" width="110" height="30" rx="15" fill="#2459b8" fill-opacity="0.85"/><rect x="570" y="704" width="160" height="30" rx="15" fill="#2459b8" fill-opacity="0.85"/>'
                 '<rect x="250" y="437" width="400" height="52" rx="26" fill="#fff" fill-opacity="0.25"/>')
    return tile(GB, bars, "#3f7be0", "#163c86", small)

