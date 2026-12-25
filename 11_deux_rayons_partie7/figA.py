# Les deux rayons sous les deux lois : multiplication (règle des signes) et addition (les sommes quittent les rayons)
import math
W,H=1240,720
BL,VI,GR,GRY='#1c7ed6','#7048e8','#2b8a3e','#adb5bd'
P=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">',
   f'<rect width="{W}" height="{H}" fill="#fff"/>',
   '<defs><marker id="ab" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#1c7ed6"/></marker>'
   '<marker id="av" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#7048e8"/></marker>'
   '<marker id="ao" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#e8590c"/></marker></defs>']
P.append('<text x="40" y="44" font-size="24" font-weight="700" fill="#212529">LES DEUX RAYONS SOUS LES DEUX LOIS</text>')
P.append('<text x="40" y="70" font-size="15" fill="#495057">La roue MS-6 n\'a que deux colonnes vivantes : le rayon 6k + 1, noté +, et le rayon 6k − 1, noté −.</text>')
def wheel(cx,cy,R,title,sub):
    P.append(f'<text x="{cx}" y="{cy-R-70}" font-size="19" font-weight="700" fill="#212529" text-anchor="middle">{title}</text>')
    P.append(f'<text x="{cx}" y="{cy-R-48}" font-size="14" fill="#495057" text-anchor="middle">{sub}</text>')
    P.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="#f8f9fa" stroke="#dee2e6" stroke-width="2"/>')
    pos={}
    for r in range(6):
        a=math.radians(-90+60*r); x=cx+R*math.cos(a); y=cy+R*math.sin(a); pos[r]=(x,y)
        live=r in (1,5); col=BL if r==1 else (VI if r==5 else GRY)
        P.append(f'<line x1="{cx}" y1="{cy}" x2="{x:.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="{5 if live else 2}" stroke-dasharray="{"none" if live else "5 5"}"/>')
        P.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="24" fill="{"#eaf6ff" if r==1 else ("#f4efff" if r==5 else "#f1f3f5")}" stroke="{col}" stroke-width="2.5"/>')
        lab={0:'0',1:'1  +',2:'2',3:'3',4:'4',5:'5  −'}[r] if False else str(r)
        P.append(f'<text x="{x:.1f}" y="{y+6:.1f}" font-size="18" font-weight="700" fill="{col}" text-anchor="middle">{r}</text>')
    lx,ly=pos[1]; P.append(f'<text x="{lx+8:.1f}" y="{ly+48:.1f}" font-size="15" font-weight="700" fill="{BL}">rayon +</text>')
    lx,ly=pos[5]; P.append(f'<text x="{lx-8:.1f}" y="{ly+48:.1f}" font-size="15" font-weight="700" fill="{VI}" text-anchor="end">rayon −</text>')
    return pos
def arc(p,q,col,mk,bend=0.35,w=2.6):
    (x1,y1),(x2,y2)=p,q; mx,my=(x1+x2)/2,(y1+y2)/2; dx,dy=x2-x1,y2-y1
    cx,cy=mx-dy*bend,my+dx*bend
    # raccourcir aux cercles
    def sh(xa,ya,xb,yb,d=27):
        L=math.hypot(xb-xa,yb-ya); return xa+(xb-xa)*d/L, ya+(yb-ya)*d/L
    sx,sy=sh(x1,y1,cx,cy); ex,ey=sh(x2,y2,cx,cy)
    P.append(f'<path d="M{sx:.1f},{sy:.1f} Q{cx:.1f},{cy:.1f} {ex:.1f},{ey:.1f}" fill="none" stroke="{col}" stroke-width="{w}" marker-end="url(#{mk})"/>')
# multiplication
pm=wheel(330,350,150,'Multiplier : on reste sur les rayons','la règle des signes')
# + x + -> + (boucle sur 1), - x - -> + (de 5 vers 1), + x - -> - (de 1 vers 5)
x1,y1=pm[1]; P.append(f'<path d="M{x1+20:.1f},{y1-18:.1f} C{x1+90:.1f},{y1-90:.1f} {x1+120:.1f},{y1+20:.1f} {x1+26:.1f},{y1+8:.1f}" fill="none" stroke="{BL}" stroke-width="2.6" marker-end="url(#ab)"/>')
arc(pm[5],pm[1],BL,'ab',-0.45)
arc(pm[1],pm[5],VI,'av',-0.45)


P.append(f'<text x="{pm[1][0]+70:.1f}" y="{pm[1][1]-62:.1f}" font-size="15" font-weight="700" fill="{BL}">+ × + = +</text>')
tx=150; ty=585
rows=[('+ × + = +','7 × 13 = 91, 7 × 7 = 49',BL),('− × − = +','5 × 11 = 55, 5 × 5 = 25',BL),('+ × − = −','7 × 5 = 35, 13 × 11 = 143',VI)]
for i,(a,b,c) in enumerate(rows):
    y=ty+i*34
    P.append(f'<text x="{tx}" y="{y}" font-size="18" font-weight="700" fill="{c}">{a}</text>')
    P.append(f'<text x="{tx+130}" y="{y}" font-size="15" fill="#495057">{b}</text>')
P.append(f'<text x="{tx}" y="{ty+100}" font-size="14" fill="#2b8a3e">Les carrés tombent tous sur le rayon + ;</text>')
P.append(f'<text x="{tx}" y="{ty+119}" font-size="14" fill="#2b8a3e">un faux ami du rayon − a des facteurs des deux rayons.</text>')
# addition
pa=wheel(910,350,150,'Additionner : on quitte les rayons','la somme de deux impairs est paire')
arc(pa[1],pa[2],'#e8590c','ao',0.35)
arc(pa[5],pa[4],'#e8590c','ao',-0.35)
P.append(f'<text x="{pa[2][0]+34:.1f}" y="{pa[2][1]-38:.1f}" font-size="15" font-weight="700" fill="#e8590c">+ + +</text>')
P.append(f'<text x="{pa[4][0]-34:.1f}" y="{pa[4][1]-38:.1f}" font-size="15" font-weight="700" fill="#e8590c" text-anchor="end">− + −</text>')

# + + - -> 0 : flèche depuis le centre-haut
x0,y0=pa[0]; P.append(f'<path d="M{pa[1][0]-10:.1f},{pa[1][1]-26:.1f} Q{x0+30:.1f},{y0-40:.1f} {x0+22:.1f},{y0-14:.1f}" fill="none" stroke="#e8590c" stroke-width="2.6" marker-end="url(#ao)"/>')
P.append(f'<path d="M{pa[5][0]+10:.1f},{pa[5][1]-26:.1f} Q{x0-30:.1f},{y0-40:.1f} {x0-22:.1f},{y0-14:.1f}" fill="none" stroke="#e8590c" stroke-width="2.6" marker-end="url(#ao)"/>')
tx=730
rows=[('+ + + → 2','7 + 13 = 20',BL),('− + − → 4','5 + 11 = 16',VI),('+ + − → 0','7 + 5 = 12, 13 + 17 = 30','#e8590c')]
for i,(a,b,c) in enumerate(rows):
    y=ty+i*34
    P.append(f'<text x="{tx}" y="{y}" font-size="18" font-weight="700" fill="{c}">{a}</text>')
    P.append(f'<text x="{tx+130}" y="{y}" font-size="15" fill="#495057">{b}</text>')
P.append(f'<text x="{tx}" y="{ty+100}" font-size="14" fill="#e8590c">La colonne d\'arrivée fixe les rayons de départ :</text>')
P.append(f'<text x="{tx}" y="{ty+119}" font-size="14" fill="#e8590c">c\'est la règle de Goldbach dans les rayons.</text>')
P.append('</svg>')
open('/home/claude/baby/pdfout/fig/rayons_lois.svg','w').write('\n'.join(P))
