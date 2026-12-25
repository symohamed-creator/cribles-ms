# Le crible MS-6 couché : les familles sont des gestes entre les deux rayons
import math
K=24
def isp(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def lpf(n):
    for d in range(2,n+1):
        if n%d==0: return d
sg=lambda n: '+' if n%6==1 else '−'
CW=46; X0=150; YP=175; YM=285; CS=36
W=X0+K*CW+60; H=590
BL,VI='#1c7ed6','#7048e8'
P=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">',f'<rect width="{W}" height="{H}" fill="#fff"/>',
 '<defs><marker id="m1" markerWidth="9" markerHeight="9" refX="7" refY="4.5" orient="auto"><path d="M0,0 L9,4.5 L0,9 z" fill="#c2255c"/></marker><marker id="m2" markerWidth="9" markerHeight="9" refX="7" refY="4.5" orient="auto"><path d="M0,0 L9,4.5 L0,9 z" fill="#0c8599"/></marker></defs>']
P.append('<text x="40" y="40" font-size="24" font-weight="700" fill="#212529">LE CRIBLE MS-6 COUCHÉ : LES FAMILLES SONT DES GESTES</text>')
P.append('<text x="40" y="66" font-size="15" fill="#495057">Chaque colonne k porte 6k − 1 en bas et 6k + 1 en haut. Additionner un écart, c\'est se déplacer ; multiplier, c\'est appliquer la règle des signes.</text>')
cx=lambda k: X0+(k-1)*CW
# bandes
P.append(f'<rect x="{X0-8}" y="{YP-6}" width="{K*CW+4}" height="{CS+12}" rx="8" fill="#eaf6ff"/>')
P.append(f'<rect x="{X0-8}" y="{YM-6}" width="{K*CW+4}" height="{CS+12}" rx="8" fill="#f4efff"/>')
P.append(f'<text x="{X0-16}" y="{YP+CS/2+6}" font-size="15" font-weight="700" fill="{BL}" text-anchor="end">6k + 1 (+)</text>')
P.append(f'<text x="{X0-16}" y="{YM+CS/2+6}" font-size="15" font-weight="700" fill="{VI}" text-anchor="end">6k − 1 (−)</text>')
for k in range(1,K+1):
    P.append(f'<text x="{cx(k)+CS/2}" y="{YM+CS+34}" font-size="11" fill="#868e96" text-anchor="middle">k={k}</text>')
def cell(n,y,k):
    pr=isp(n); fill,txt=('#b2f2bb','#2b8a3e') if pr else ('#ffd8a8','#e8590c')
    r=int(round(n**.5)); sq=(r*r==n)
    P.append(f'<rect x="{cx(k)}" y="{y}" width="{CS}" height="{CS}" rx="6" fill="{fill}"' + (' stroke="#7b2cbf" stroke-width="3"' if sq else '') + '/>')
    P.append(f'<text x="{cx(k)+CS/2}" y="{y+CS/2+5}" font-size="13" font-weight="{700 if pr else 400}" fill="{txt}" text-anchor="middle">{n}</text>')
    if not pr:
        a=lpf(n); b=n//a
        lab=f'{sg(a)}×{sg(b)}'
        yy=y-8 if y==YP else y+CS+16
        P.append(f'<text x="{cx(k)+CS/2}" y="{yy}" font-size="11" font-weight="700" fill="#e8590c" text-anchor="middle">{lab}</text>')
for k in range(1,K+1):
    cell(6*k+1,YP,k); cell(6*k-1,YM,k)
# jumeaux : même colonne
for k in range(1,K+1):
    if isp(6*k-1) and isp(6*k+1):
        x=cx(k)+CS/2
        P.append(f'<line x1="{x}" y1="{YP+CS}" x2="{x}" y2="{YM}" stroke="#2b8a3e" stroke-width="5" stroke-linecap="round"/>')
# cousins : (6k+1, 6k+5) = haut k -> bas k+1
for k in range(1,K):
    if isp(6*k+1) and isp(6*k+5):
        P.append(f'<line x1="{cx(k)+CS-4}" y1="{YP+CS-2}" x2="{cx(k+1)+4}" y2="{YM+2}" stroke="#f08c00" stroke-width="2.6" stroke-dasharray="5 3"/>')
# Sophie Germain (rayon -) : p -> 2p+1, arcs sous la bande -
for p in (5,11,23,41,53,83,89,113,131):
    q=2*p+1
    if q<=6*K-1 and isp(p) and isp(q):
        k1=(p+1)//6; k2=(q+1)//6; x1=cx(k1)+CS/2; x2=cx(k2)+CS/2; yb=YM+CS+44
        h=18+ (k2-k1)*7
        P.append(f'<path d="M{x1},{yb} Q{(x1+x2)/2},{yb+h} {x2},{yb}" fill="none" stroke="#c2255c" stroke-width="2.4" marker-end="url(#m1)"/>')
# Cunningham de seconde espèce (rayon +) : p -> 2p - 1, arcs au-dessus
for p in (7,19,31,37,61,79):
    q=2*p-1
    if q<=6*K+1 and isp(p) and isp(q):
        k1=(p-1)//6; k2=(q-1)//6; x1=cx(k1)+CS/2; x2=cx(k2)+CS/2; yt=YP-24
        h=18+(k2-k1)*6
        P.append(f'<path d="M{x1},{yt} Q{(x1+x2)/2},{yt-h} {x2},{yt}" fill="none" stroke="#0c8599" stroke-width="2.4" marker-end="url(#m2)"/>')
# légende
ly=H-120
items=[('<line x1="0" y1="0" x2="0" y2="18" stroke="#2b8a3e" stroke-width="5"/>','jumeaux p, p + 2 : une même colonne k, les deux rayons'),
       ('<line x1="-8" y1="0" x2="10" y2="18" stroke="#f08c00" stroke-width="2.6" stroke-dasharray="5 3"/>','cousins p, p + 4 : de + en k à − en k + 1'),
       ('<path d="M-10,0 Q0,16 10,0" fill="none" stroke="#c2255c" stroke-width="2.4"/>','Sophie Germain p → 2p + 1 : reste sur le rayon −'),
       ('<path d="M-10,16 Q0,0 10,16" fill="none" stroke="#0c8599" stroke-width="2.4"/>','p → 2p − 1 : reste sur le rayon +')]
for i,(g,t) in enumerate(items):
    x=60+(i%2)*640; y=ly+(i//2)*34
    P.append(f'<g transform="translate({x},{y-14})">{g}</g><text x="{x+24}" y="{y}" font-size="14" fill="#343a40">{t}</text>')
y=ly+72
P.append(f'<rect x="50" y="{y-14}" width="18" height="18" rx="4" fill="#b2f2bb"/><text x="76" y="{y}" font-size="14" fill="#343a40">premier</text>')
P.append(f'<rect x="170" y="{y-14}" width="18" height="18" rx="4" fill="#ffd8a8"/><text x="196" y="{y}" font-size="14" fill="#343a40">faux ami, avec les rayons de ses deux facteurs (règle des signes)</text>')
P.append(f'<rect x="700" y="{y-14}" width="18" height="18" rx="4" fill="#ffd8a8" stroke="#7b2cbf" stroke-width="3"/><text x="726" y="{y}" font-size="14" fill="#343a40">carré : toujours sur le rayon +</text>')
P.append('</svg>')
open('/home/claude/baby/pdfout/fig/ms6_gestes.svg','w').write('\n'.join(P))
