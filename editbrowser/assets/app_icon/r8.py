import cairosvg, json, os, sys
sys.path.insert(0,'.')
from r7 import tile, GB, S2
EX='''<linearGradient id="dark" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#22324f"/><stop offset="1" stop-color="#151f33"/></linearGradient>
<linearGradient id="ideo" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#dfe7f3"/></linearGradient>
<radialGradient id="glow"><stop offset="0" stop-color="#ffb43c" stop-opacity="0.55"/><stop offset="1" stop-color="#ffb43c" stop-opacity="0"/></radialGradient>'''
D=GB+EX
def window(fill="url(#card)", bar="#dce5f2", small=False, dots=True):
    w=(f'<rect x="170" y="230" width="684" height="560" rx="64" fill="{fill}" filter="url(#soft)"/>'
       f'<path d="M170 294 a64 64 0 0 1 64 -64 h556 a64 64 0 0 1 64 64 v34 h-684 z" fill="{bar}"/>')
    if dots and not small:
        w+=''.join(f'<circle cx="{x}" cy="282" r="15" fill="{c}"/>' for x,c in [(236,"#ef6b5b"),(284,"#f5b83d"),(332,"#5cc07a")])
    return w
def gene(y=660, line="#8ea6c8", small=False):
    return (f'<line x1="214" y1="{y}" x2="810" y2="{y}" stroke="{line}" stroke-width="{22 if small else 12}" stroke-linecap="round"/>'
            f'<rect x="230" y="{y-48}" width="120" height="96" rx="20" fill="url(#exb)"/>'
            f'<rect x="450" y="{y-56}" width="130" height="112" rx="22" fill="url(#exa)"/>'
            f'<rect x="680" y="{y-48}" width="110" height="96" rx="20" fill="url(#exb)"/>')
SEL='<rect x="430" y="328" width="170" height="462" fill="#f5a623" fill-opacity="0.22"/><rect x="430" y="328" width="8" height="462" fill="#f08a12"/><rect x="592" y="328" width="8" height="462" fill="#f08a12"/>'
def T1(small):
    # window with read pileup instead of coverage
    reads=''
    if not small:
        rows=[(214,420,"#9fc0ee"),(450,800,"#f3cf94"),(260,560,"#f3cf94"),(590,810,"#9fc0ee"),(214,380,"#9fc0ee"),(410,700,"#9fc0ee"),(730,810,"#f3cf94")]
        ys=[360,360,410,410,460,460,460]
        for (a,b,c),y in zip(rows,ys): reads+=f'<rect x="{a}" y="{y}" width="{b-a}" height="32" rx="10" fill="{c}"/>'
    else:
        reads='<rect x="214" y="380" width="596" height="60" rx="18" fill="#9fc0ee"/><rect x="214" y="470" width="596" height="60" rx="18" fill="#f3cf94"/>'
    return tile(D, window(small=small)+SEL+reads+gene(small=small), "#2f6fd6", "#12306e")
def T2(small):
    # dark-mode window on a bright tile, amber glow on the edited exon
    body=window(fill="url(#dark)", bar="#2c3d5e", small=small)
    body+='<rect x="430" y="328" width="170" height="462" fill="#f5a623" fill-opacity="0.16"/>'
    if not small:
        body+='<path d="M210 560 C290 520 330 420 400 430 S500 380 540 400 S650 470 700 450 S780 500 814 560 Z" fill="#5b93e6" fill-opacity="0.45"/>'
        body+='<circle cx="515" cy="660" r="150" fill="url(#glow)"/>'
    body+=gene(line="#5f7398", small=small)
    return tile(D, body, "#5aa0ff", "#2a5fc7")
def T3(small):
    # chromosome ideogram on top, zoom wedge opening onto a gene card below
    ideo=('<rect x="170" y="230" width="684" height="96" rx="48" fill="url(#ideo)" filter="url(#softs)"/>'
          '<rect x="520" y="230" width="16" height="96" fill="#9db3d3"/>')
    if not small:
        ideo+=''.join(f'<rect x="{x}" y="230" width="{w}" height="96" fill="#b8c9e2"/>' for x,w in [(260,40),(370,26),(640,44),(760,28)])
    ideo+='<rect x="420" y="214" width="70" height="128" rx="14" fill="none" stroke="#f5a623" stroke-width="12"/>'
    wedge='<path d="M420 342 L190 520 H834 L490 342 Z" fill="#ffffff" fill-opacity="0.16"/>'
    card=('<rect x="170" y="500" width="684" height="300" rx="56" fill="url(#card)" filter="url(#soft)"/>')+gene(y=650, small=small)
    return tile(D, ideo+wedge+card, "#2f6fd6", "#12306e")
def T4(small):
    # S2 with a lens: magnifier over the amber exon
    s=window(small=small)+(SEL if not small else '')+gene(small=small)
    if not small:
        s+='<path d="M210 560 C290 520 330 420 400 430 S500 380 540 400 S650 470 700 450 S780 500 814 560 Z" fill="url(#cov)"/>'
    s+=('<circle cx="515" cy="660" r="120" fill="#ffffff" fill-opacity="0.18" stroke="#ffffff" stroke-width="30" filter="url(#softs)"/>'
        '<line x1="600" y1="745" x2="700" y2="845" stroke="#ffffff" stroke-width="44" stroke-linecap="round" filter="url(#softs)"/>')
    return tile(D, s, "#2f6fd6", "#12306e")

