import subprocess
exec(open('/home/claude/baby/pdfout/figs_visuels.py',encoding='utf-8').read().split('# ----------------------------------------------------------------')[0])
def isp(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
W,H=1640,630
o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" {FONT}>',f'<rect width="{W}" height="{H}" fill="#fff"/>',
   t(40,52,"UNE FENÊTRE QUI GLISSE SUR LA COLONNE 6m + 1",32,INK,"700"),
   t(40,88,"Une fenêtre de 14 lignes compte les premiers de la colonne ; on raye à la main 14 cases d'affilée, plus que le seuil de la marche 41² (13 cases).",18,SUB)]
m0,m1=270,318; hole=range(290,304)
tw,th,gp=21,34,3; x0=300
rows=[("vrais premiers","fenêtre au milieu",(283,296),False),("avec le trou","fenêtre avant le trou",(274,287),True),("avec le trou","fenêtre sur le trou",(290,303),True),("avec le trou","fenêtre après le trou",(304,317),True)]
y=140
for lab,sub,win,wh in rows:
    o.append(t(40,y+16,lab,19,INK,"700")); o.append(t(40,y+38,sub,16,SUB))
    cnt=0
    for i,m in enumerate(range(m0,m1+1)):
        n=6*m+1; x=x0+i*(tw+gp)
        if wh and m in hole:
            o.append(f'<rect x="{x}" y="{y}" width="{tw}" height="{th}" rx="4" fill="#fff5f5" stroke="{RED}" stroke-width="1.3" stroke-dasharray="3 2"/>')
            o.append(f'<line x1="{x+3}" y1="{y+th-3}" x2="{x+tw-3}" y2="{y+3}" stroke="{RED}" stroke-width="1.2"/>')
        elif n in (1681,1849):
            o.append(f'<rect x="{x}" y="{y}" width="{tw}" height="{th}" rx="4" fill="#e7f5ff" stroke="{BLUE}" stroke-width="2"/>')
        elif isp(n):
            o.append(f'<rect x="{x}" y="{y}" width="{tw}" height="{th}" rx="4" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.4"/>')
            if win[0]<=m<=win[1]: cnt+=1
        else:
            o.append(f'<rect x="{x}" y="{y}" width="{tw}" height="{th}" rx="4" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
    a=win[0]-m0; b=win[1]-m0
    o.append(f'<rect x="{x0+a*(tw+gp)-6}" y="{y-7}" width="{(b-a+1)*(tw+gp)+9}" height="{th+14}" rx="8" fill="none" stroke="{PURPLE}" stroke-width="3.2"/>')
    xc=x0+(m1-m0+1)*(tw+gp)+24
    col=GREEN if cnt else RED
    o.append(t(xc,y+16,f"{cnt} premier{'s' if cnt>1 else ''}",19,col,"700")); o.append(t(xc,y+38,"attendu ≈ 5,6",15,SUB))
    y+=82
# reperes carres
for n,lab in ((1681,"41²"),(1849,"43²")):
    i=(n-1)//6-m0; o.append(t(x0+i*(tw+gp)+tw/2,132,lab,15,BLUE,"700","middle"))
# jauge
gy=y+30
o.append(t(40,gy,"Ce que verrait la loi cumulée, mesuré près de 10⁹ (fenêtres de √N, trou de 4√N) : l'erreur E(N) ÷ hN de la colonne",18,INK,"700"))
gx,gw,gh=40,1560,34; yy=gy+40
X=lambda v:gx+gw*v
o.append(f'<rect x="{gx}" y="{yy}" width="{gw}" height="{gh}" rx="8" fill="{PALE}" stroke="{LIGHT}"/>')
o.append(f'<rect x="{gx}" y="{yy}" width="{X(0.148)-gx:.1f}" height="{gh}" rx="8" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.5"/>')
o.append(t(X(0.074),yy+23,"toléré par G",16,GREEN,"700","middle"))
for v,l in ((0,"0"),(0.148,"0,148"),(0.5,"0,5"),(1,"1")): o.append(t(X(v),yy+gh+22,l,14,GREY,"400","middle"))
o.append(f'<line x1="{X(0.006):.1f}" y1="{yy-10}" x2="{X(0.006):.1f}" y2="{yy+gh+4}" stroke="{PURPLE}" stroke-width="3"/>')
o.append(t(X(0.006)+8,yy-14,"vrais premiers : 0,006",16,PURPLE,"700"))
o.append(f'<line x1="{X(0.89):.1f}" y1="{yy-10}" x2="{X(0.89):.1f}" y2="{yy+gh+4}" stroke="{RED}" stroke-width="3"/>')
o.append(t(X(0.89),yy-14,"avec le trou : 0,89, six fois le seuil",16,RED,"700","end"))
o.append('</svg>')
open('fenetre_trou_article.svg','w').write("\n".join(o))
subprocess.run(['rsvg-convert','-w','1640','fenetre_trou_article.svg','-o','/tmp/viz/fa.png'])
