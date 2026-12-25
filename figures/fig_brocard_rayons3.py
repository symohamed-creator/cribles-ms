import math
exec(open('figs_visuels.py',encoding='utf-8').read().split('# ----------------------------------------------------------------')[0])
def isp(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def spf(n):
    i=2
    while i*i<=n:
        if n%i==0: return i
        i+=1
    return n
d=[l.split() for l in open('/home/claude/baby/brocard_rayons/marches.txt')]
d=[(int(a),int(b),int(c),int(e),float(f)) for a,b,c,e,f in d]
W,H=1500,590
o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" {FONT}>',f'<rect width="{W}" height="{H}" fill="#fff"/>',
   t(40,52,"BROCARD SUR LES DEUX RAYONS",34,INK,"700"),
   t(40,88,"Chaque marche de p² à q² doit porter au moins deux premiers sur le rayon 6k + 1 et deux sur le rayon 6k − 1.",19,SUB)]
# panneau gauche
o.append(t(40,140,"1.  La marche la plus serrée : de 41² à 43²",21,INK,"700"))
o.append(t(40,166,"vert : premier ; orange : faux ami, avec son plus petit facteur",16,SUB))
cw,ch=47,46; x0=40
y=214
for lab,r in (("6k + 1",1),("6k − 1",5)):
    nums=[n for n in range(1682,1849) if n%6==r]; npr=sum(isp(n) for n in nums)
    o.append(t(x0,y-10,f"rayon {lab}",17,PURPLE,"700"))
    for i,n in enumerate(nums):
        row,col=divmod(i,14); xx=x0+col*cw; yy=y+row*(ch+6)
        if isp(n):
            o.append(f'<rect x="{xx}" y="{yy}" width="{cw-4}" height="{ch}" rx="6" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.8"/>'); o.append(t(xx+(cw-4)/2,yy+29,n,13,GREEN,"700","middle"))
        else:
            o.append(f'<rect x="{xx}" y="{yy}" width="{cw-4}" height="{ch}" rx="6" fill="{ORANGEBG}" stroke="{ORANGE}" stroke-width="1.3"/>'); o.append(t(xx+(cw-4)/2,yy+20,n,12,ORANGE,"400","middle")); o.append(t(xx+(cw-4)/2,yy+38,f"×{spf(n)}",12,ORANGE,"700","middle"))
    yb=y+2*(ch+6)+16
    if npr==8: o.append(t(x0,yb,"8 premiers pour 11,3 attendus : 0,71, le plus bas jusqu'à 10¹⁰",17,INK,"700"))
    else: o.append(t(x0,yb,f"{npr} premiers pour 11,3 attendus",17,SUB))
    y=yb+44
# panneau droit
px=760
o.append(t(px,140,"2.  Toutes les marches jusqu'à 10¹⁰",21,INK,"700"))
o.append(t(px,166,"rayon le plus pauvre ÷ son attendu, un point par marche",16,SUB))
gx,gy,gw,gh=px+50,195,640,300
lx0,lx1=math.log10(4.5),math.log10(1.1e5)
X=lambda p:gx+(math.log10(p)-lx0)/(lx1-lx0)*gw
Y=lambda v:gy+gh-v/1.25*gh
for v in (0,0.25,0.5,0.75,1.0,1.25):
    o.append(f'<line x1="{gx}" y1="{Y(v):.1f}" x2="{gx+gw}" y2="{Y(v):.1f}" stroke="{PALE}" stroke-width="1.2"/>'); o.append(t(gx-10,Y(v)+5,f"{v:g}".replace('.',','),14,GREY,"400","end"))
for k,lab in ((1,"10"),(2,"100"),(3,"1 000"),(4,"10⁴"),(5,"10⁵")):
    xx=X(10**k); o.append(f'<line x1="{xx:.1f}" y1="{gy}" x2="{xx:.1f}" y2="{gy+gh}" stroke="{PALE}" stroke-width="1.2"/>'); o.append(t(xx,gy+gh+22,lab,14,GREY,"400","middle"))
o.append(t(gx+gw,gy+gh+46,"gardien p",15,SUB,"400","end"))
o.append(f'<line x1="{gx}" y1="{Y(1):.1f}" x2="{gx+gw}" y2="{Y(1):.1f}" stroke="{SUB}" stroke-width="1.3" stroke-dasharray="3 4"/>'); o.append(t(gx+gw,Y(1)-9,"l'attendu",14,SUB,"400","end"))
for p,q,c,e,E in d:
    if q-p>2: o.append(f'<circle cx="{X(p):.1f}" cy="{Y(min(c,e)/E):.1f}" r="1.8" fill="{PURPLE}" fill-opacity="0.28"/>')
for p,q,c,e,E in d:
    if q-p==2: o.append(f'<circle cx="{X(p):.1f}" cy="{Y(min(c,e)/E):.1f}" r="2.2" fill="{GREEN}" fill-opacity="0.75"/>')
pts=[(X(p),Y(min(2/E,1.25))) for p,q,c,e,E in d if q-p==2]
o.append('<polyline points="'+" ".join(f"{a:.1f},{b:.1f}" for a,b in pts)+f'" fill="none" stroke="{RED}" stroke-width="2.6" stroke-dasharray="8 6"/>')
o.append(t(X(250),Y(0.12),"le seuil de deux premiers tombe vers 0",16,RED,"700"))
ax,ay=X(41),Y(0.707)
o.append(f'<circle cx="{ax:.1f}" cy="{ay:.1f}" r="7" fill="none" stroke="{INK}" stroke-width="1.8"/>')
o.append(f'<line x1="{ax+7:.1f}" y1="{ay+5:.1f}" x2="{X(150):.1f}" y2="{Y(0.42):.1f}" stroke="{GREY}" stroke-width="1.4"/>')
o.append(t(X(155),Y(0.42)+5,"p = 41 : 0,71",16,INK,"700"))
ly=gy+gh+80
o.append(f'<circle cx="{gx+6}" cy="{ly-5}" r="6" fill="{PURPLE}" fill-opacity="0.5"/>'); o.append(t(gx+18,ly,"autres marches",15,SUB))
o.append(f'<circle cx="{gx+170}" cy="{ly-5}" r="6" fill="{GREEN}"/>'); o.append(t(gx+182,ly,"marches de jumeaux",15,SUB))
o.append(f'<line x1="{gx+360}" y1="{ly-5}" x2="{gx+400}" y2="{ly-5}" stroke="{RED}" stroke-width="2.6" stroke-dasharray="8 6"/>'); o.append(t(gx+408,ly,"seuil (jumeaux)",15,SUB))
o.append('</svg>')
open('fig/brocard_rayons.svg','w').write("\n".join(o))
