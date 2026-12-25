import math, subprocess
exec(open('/home/claude/baby/pdfout/figs_visuels.py',encoding='utf-8').read().split('# ----------------------------------------------------------------')[0])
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
def tile(x,y,w,h,n,kind,small=False,label=True):
    o=[]
    fs=12 if small else 13
    if kind=='p':
        o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.4"/>')
        if label: o.append(t(x+w/2,y+h/2+fs*0.36,n,fs,GREEN,"700","middle"))
    elif kind=='c':
        o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="#e7f5ff" stroke="{BLUE}" stroke-width="2"/>')
        if label: o.append(t(x+w/2,y+h/2+fs*0.36,n,fs,BLUE,"700","middle"))
    elif kind=='h':  # raye a la main
        o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="#fff5f5" stroke="{RED}" stroke-width="1.4" stroke-dasharray="3 2"/>')
        o.append(f'<line x1="{x+4}" y1="{y+h-4}" x2="{x+w-4}" y2="{y+4}" stroke="{RED}" stroke-width="1.2"/>')
    else:
        o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
        if label:
            o.append(t(x+w*0.42,y+h/2+fs*0.36,n,fs-1,GREY,"400","middle"))
            o.append(t(x+w-5,y+h/2+fs*0.36,f"×{spf(n)}",fs-3,ORANGE,"700","end"))
    return o

# ================= Figure 1
W,H=1840,875
o=head(W,H,"LES TROUS D'UNE MARCHE, LIGNE PAR LIGNE DU MS-6",
       "La ligne m porte 6m − 1 et 6m + 1. Un trou est une suite de cases sans premier dans une colonne ; pour qu'une marche échoue, il en faut un de 2p + 2.")
p,q=41,43; A,B=p*p,q*q
m0,m1=280,308
x0,y0=300,165; cw,ch,gap=150,19,3
o.append(t(60,y0-38,"1.  La marche de 41² = 1 681 à 43² = 1 849",21,INK,"700"))
o.append(t(x0+cw/2,y0-10,"6m − 1",18,PURPLE,"700","middle")); o.append(t(x0+cw+16+cw/2,y0-10,"6m + 1",18,PURPLE,"700","middle"))
cols={}
for j,(r,dx) in enumerate(((-1,0),(1,cw+16))):
    seq=[]
    for i,m in enumerate(range(m0,m1+1)):
        n=6*m+r; y=y0+i*(ch+gap); x=x0+dx
        inside=A<n<B
        kind='c' if n in (A,B) else ('p' if isp(n) else 'f')
        g=tile(x,y,cw,ch,n,kind)
        if not inside and kind!='c': g=[f'<g opacity="0.35">']+g+['</g>']
        o+=g
        seq.append((m,n,inside,kind))
    cols[r]=seq
# m labels
for i,m in enumerate(range(m0,m1+1)):
    pass
# trous les plus longs (dans la marche, bords compris)
def longest(seq):
    best=(0,None,None); run=0; st=None
    for k,(m,n,inside,kind) in enumerate(seq):
        if not inside: continue
        if kind=='f':
            if run==0: st=k
            run+=1
            if run>best[0]: best=(run,st,k)
        else: run=0
    return best
xs={-1:x0-14,1:x0+2*cw+16+14}
for r in (-1,1):
    L,a,b=longest(cols[r])
    ya=y0+a*(ch+gap); yb=y0+b*(ch+gap)+ch; xx=xs[r]
    d=-1 if r==-1 else 1
    o.append(f'<path d="M{xx-6*d:.1f},{ya} L{xx:.1f},{ya} L{xx:.1f},{yb} L{xx-6*d:.1f},{yb}" fill="none" stroke="{RED}" stroke-width="2.4"/>')
    lab=f"plus long trou : {L} case{'s' if L>1 else ''} vide{'s' if L>1 else ''}"
    o.append(t(xx+10*d,(ya+yb)/2+5,lab,15,RED,"700","start" if d>0 else "end"))
# regle du seuil
s=(2*p+2)//6-1
rx=x0+2*cw+16+290; ry=y0+2*(ch+gap)
o.append(f'<rect x="{rx}" y="{ry}" width="26" height="{s*(ch+gap)-gap}" rx="6" fill="#fff5f5" stroke="{RED}" stroke-width="2"/>')
for k in range(1,s): o.append(f'<line x1="{rx}" y1="{ry+k*(ch+gap)-2}" x2="{rx+26}" y2="{ry+k*(ch+gap)-2}" stroke="{RED}" stroke-opacity="0.45"/>')
o.append(t(rx+40,ry+18,"le seuil",17,RED,"700"))
o.append(t(rx+40,ry+42,f"un trou de 2p + 2 = {2*p+2},",15,SUB))
o.append(t(rx+40,ry+64,f"soit {s} cases vides d'affilée",15,SUB))
o.append(t(rx+40,ry+86,"dans une même colonne",15,SUB))
o.append(t(rx+40,ry+122,"Ici, la colonne la plus",15,INK))
o.append(t(rx+40,ry+144,"trouée n'en vide que",15,INK))
L1=max(longest(cols[-1])[0],longest(cols[1])[0])
o.append(t(rx+40,ry+166,f"{L1} sur {s}.",15,INK,"700"))
# legende
ly=y0+(m1-m0+1)*(ch+gap)+24
o+=tile(x0,ly,46,24,"",'p',label=False); o.append(t(x0+56,ly+18,"premier",15,SUB))
o+=tile(x0+150,ly,46,24,"",'f',label=False); o.append(t(x0+206,ly+18,"faux ami, avec son gardien",15,SUB))
o+=tile(x0+430,ly,46,24,"",'c',label=False); o.append(t(x0+486,ly+18,"carré d'un premier : bord de la marche",15,SUB))
# ---- panneau droit : l'escalier des seuils
px=1230; py=165
o.append(t(px,py-38,"2.  Plus haut dans l'escalier, le seuil s'éloigne",21,INK,"700"))
o.append(t(px,py-12,"le seuil et le plus long trou des deux colonnes, en cases vides d'affilée",15,SUB))
d={}
for l in open('/tmp/viz/gaps.txt'):
    a,b,c=map(int,l.split()); d[a]=(b,c)
rows=[41,401,4001,40009,99989]
bw=560
for i,pp in enumerate(rows):
    g=max(d[pp]); sc=(2*pp+2)/6-1; hc=round(g/6)-1
    yy=py+40+i*118
    o.append(t(px,yy,f"marche de {pp:,}²".replace(","," "),17,INK,"700"))
    o.append(f'<rect x="{px}" y="{yy+14}" width="{bw}" height="26" rx="6" fill="#fff5f5" stroke="{RED}" stroke-width="1.6"/>')
    hw=max(bw*hc/sc,3)
    o.append(f'<rect x="{px}" y="{yy+14}" width="{hw:.1f}" height="26" rx="6" fill="{ORANGEBG}" stroke="{ORANGE}" stroke-width="1.8"/>')
    pct=100*hc/sc
    ps=f"{pct:.1f}".replace('.',',') if pct>=1 else f"{pct:.2f}".replace('.',',')
    o.append(t(px,yy+64,f"seuil : {round(sc):,} cases".replace(","," ")+f"  ·  plus long trou : {round(hc):,} cases".replace(","," "),15,SUB))
    o.append(t(px+bw,yy+64,f"{ps} %",17,ORANGE,"700","end"))
o.append(t(px,py+40+5*118-8,"Le seuil grandit comme p, le plus long trou comme ln² p :",16,INK,"700"))
o.append(t(px,py+40+5*118+16,"la marge s'élargit à chaque marche de l'escalier.",16,INK,"700"))
o.append('</svg>')
open('/home/claude/baby/figures_hors_article/trous_marche_article.svg','w').write("\n".join(o))


subprocess.run(['rsvg-convert','-w','1840','/home/claude/baby/figures_hors_article/trous_marche_article.svg','-o','/tmp/viz/ta.png'])
