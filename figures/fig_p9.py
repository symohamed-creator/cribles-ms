# Figures de la partie 9, dans l'univers des cribles MS
import math, subprocess
exec(open('/home/claude/baby/pdfout/figs_visuels.py',encoding='utf-8').read().split('# ----------------------------------------------------------------')[0])
OUT='/home/claude/baby/pdfout/fig/'
_t=t
FM=1.35
def t(x,y,s,size=16,fill=INK,weight="400",anchor="start",style=""):
    return _t(x,y,s,round(size*FM,1),fill,weight,anchor,style)
def head(w,h,title,sub,sub2=None):
    o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" {FONT}>',
       f'<rect width="{w}" height="{h}" fill="#fff"/>', _t(60,58,title,36,INK,"700"), _t(60,98,sub,22,SUB)]
    if sub2: o.append(_t(60,128,sub2,22,SUB))
    return o
def spf(n):
    i=2
    while i*i<=n:
        if n%i==0: return i
        i+=1
    return n
def isp(n): return n>1 and spf(n)==n
def tile(x,y,w,h,n,kind,fs=17,sub=None):
    o=[]
    if kind=='p':
        o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="6" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.6"/>')
        col=GREEN
    elif kind=='c':
        o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="6" fill="#e7f5ff" stroke="{BLUE}" stroke-width="2.2"/>')
        col=BLUE
    elif kind=='h':
        o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="6" fill="#fff5f5" stroke="{RED}" stroke-width="1.4" stroke-dasharray="4 3"/>')
        o.append(f'<line x1="{x+6:.1f}" y1="{y+h-6:.1f}" x2="{x+w-6:.1f}" y2="{y+6:.1f}" stroke="{RED}" stroke-width="1.4"/>')
        col=RED
    elif kind=='v':  # case vide (trou)
        o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="4" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
        col=GREY
    else:  # faux ami
        o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="6" fill="{PALE}" stroke="{LIGHT}" stroke-width="1.2"/>')
        col=GREY
    if n!='' and kind!='v':
        if kind=='f':
            o.append(t(x+w*0.40,y+h/2+fs*0.36,n,fs-1,GREY,"400","middle"))
            o.append(t(x+w-7,y+h/2+fs*0.36,f"×{spf(int(n))}",fs-4,ORANGE,"700","end"))
        else:
            o.append(t(x+w/2,y+h/2+fs*0.36,n,fs,col,"700","middle"))
    if sub: o.append(t(x+w/2,y+h+fs+2,sub,fs-4,SUB,"400","middle"))
    return o
def save(name,o,w):
    o.append('</svg>'); open(OUT+name,'w').write("\n".join(o))
    subprocess.run(['rsvg-convert','-w',str(w),OUT+name,'-o','/tmp/p9/'+name.replace('.svg','.png')])

# ======================= A. course et succession
W,H=1700,930
o=head(W,H,"LE MS-30 EN COURSE ET EN SUCCESSION",
       "Mesuré jusqu'à 2·10⁹. Les colonnes carrées, 1 et 19, reçoivent tous les carrés de premiers (121, 169, 289, 361…).")
o.append(t(60,170,"1.  Qui mène la course ?",23,INK,"700"))
o.append(t(60,200,"Part du temps où chaque colonne devance la colonne 19",16,SUB))
cx,cy,R=390,480,235
ring=[1,7,11,13,17,23,29]
pos={19:(cx,cy)}
for k,c in enumerate(ring):
    a_=2*math.pi*k/7-math.pi/2
    pos[c]=(cx+R*math.cos(a_),cy+R*math.sin(a_))
typ={7:('m5',98.2),11:('mir',99.8),13:('m5',98.4),17:('m15',99.7),23:('m15',99.3),29:('m3',97.2)}
tc={'m15':PURPLE,'mir':TEAL,'m5':ORANGE,'m3':RED}
bx,by=pos[19]
for c,(ty,v) in typ.items():
    x2,y2=pos[c]
    o.append(f'<line x1="{bx:.1f}" y1="{by:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{tc[ty]}" stroke-width="3.6" stroke-opacity="0.9"/>')
x1,y1=pos[1]
o.append(f'<line x1="{bx:.1f}" y1="{by:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{BLUE}" stroke-width="2.8" stroke-dasharray="8 6"/>')
def pill(mx,my,lab,col):
    o.append(f'<rect x="{mx-54:.1f}" y="{my-19:.1f}" width="108" height="36" rx="18" fill="#fff" stroke="{col}" stroke-width="2"/>')
    o.append(t(mx,my+7,lab,16,col,"700","middle"))
for c,(ty,v) in typ.items():
    x2,y2=pos[c]; f=0.57
    pill(bx+(x2-bx)*f,by+(y2-by)*f,f"{v:.1f}".replace('.',',')+" %",tc[ty])
pill(bx,by+(y1-by)*0.57,"46 %",BLUE)
for c in [19]+ring:
    x,y=pos[c]; kind='c' if c in (1,19) else 'p'
    o+=tile(x-46,y-29,92,58,str(c),kind,fs=22)
leg=[('m15',"deux gardiens séparent","98,4"),('mir',"miroirs, a ≡ −b","97,9"),('m5',"cousines par 5","96,5"),('m3',"cousines par 3","95,5")]
o.append(t(60,782,"prévu sous LI :",15,INK,"700"))
for i,(k,s_,p_) in enumerate(leg):
    xx=60+(i%2)*360; yy=820+(i//2)*36
    o.append(f'<line x1="{xx}" y1="{yy-7}" x2="{xx+34}" y2="{yy-7}" stroke="{tc[k]}" stroke-width="5"/>')
    o.append(t(xx+44,yy,f"{s_} : {p_} %",15,SUB))
# --- panneau 2
px=830
o.append(t(px,170,"2.  Où tombe le premier suivant ?",23,INK,"700"))
o.append(t(px,200,"Après un premier de la colonne a, part des cas où le suivant",16,SUB))
o.append(t(px,252,"écarts écrits depuis la colonne 1)",16,SUB))
o.append(t(px,226,"tombe k cases vivantes plus loin (moyenne des huit colonnes ;",16,SUB))
vals=[21.9,18.3,15.7,12.9,10.1,8.5,7.3,5.3]
labs=["+ 6","+ 10","+ 12","+ 16","+ 18","+ 22","+ 28","+ 30"]
tw,th,g=80,56,8
y0=760; sx=px+128
o+=tile(px,y0,112,th,"p",'p',fs=22)
o.append(t(px+56,y0+th+30,"départ",15,SUB,"400","middle"))
u=18
for k,v in enumerate(vals):
    x=sx+k*(tw+g); last=(k==7)
    fill_,st_=("#e7f5ff",BLUE) if last else (GREENBG,GREEN)
    o+=tile(x,y0,tw,th,labs[k],'c' if last else 'p',fs=15)
    n=int(v); fr=v-n; ch=u-4
    for j in range(n):
        yy=y0-12-(j+1)*u
        o.append(f'<rect x="{x+8}" y="{yy:.1f}" width="{tw-16}" height="{ch}" rx="3" fill="{fill_}" stroke="{st_}" stroke-width="1"/>')
    if fr>0.05:
        hh=ch*fr; yy=y0-12-n*u-u+(ch-hh)
        o.append(f'<rect x="{x+8}" y="{yy:.1f}" width="{tw-16}" height="{hh:.1f}" rx="2" fill="{fill_}" stroke="{st_}" stroke-width="1"/>')
    top=y0-12-v*u
    o.append(t(x+tw/2,top-12,f"{v:.1f}".replace('.',','),17,st_,"700","middle"))
    o.append(t(x+tw/2,y0+th+30,f"k = {k+1}",15,SUB,"400","middle"))
yh=y0-12-12.5*u
xe=sx+8*(tw+g)-g
o.append(f'<line x1="{px}" y1="{yh:.1f}" x2="{xe}" y2="{yh:.1f}" stroke="{INK}" stroke-width="1.8" stroke-dasharray="9 6"/>')
o.append(t(px,yh-40,"au hasard :",15,INK,"700")); o.append(t(px,yh-14,"12,5 %",15,INK,"700"))
o.append(t(sx+7*(tw+g)+tw/2,y0-12-5.3*u-64,"sa propre",15,BLUE,"700","middle"))
o.append(t(sx+7*(tw+g)+tw/2,y0-12-5.3*u-42,"colonne",15,BLUE,"700","middle"))
o.append(t(px,y0+th+76,"En %. Pour retomber dans sa colonne (k = 8, écart 30), le suivant",15,INK))
o.append(t(px,y0+th+104,"doit enjamber les sept autres cases vivantes du tour.",15,INK))
save('p9_course_succession.svg',o,1700)

# ======================= C. ecarts
gaps={}
for l in open('/tmp/p9/gaps.txt'):
    a=l.split()
    if a[0].isdigit(): gaps[int(a[0])]=float(a[1])
W,H=1700,690
o=head(W,H,"LES ÉCARTS ENTRE PREMIERS CONSÉCUTIFS, JUSQU'À 10⁷",
       "Chaque case vaut 0,5 % des écarts. Un écart multiple de 6 garde le rayon du MS-6 ; les autres font passer d'un rayon à l'autre.")
bx0,by0=90,600; bw,gp=40,12; u=13  # px par 0,5 %
for i,gv in enumerate(range(2,50,2)):
    v=gaps[gv]; x=bx0+i*(bw+gp)
    if gv%6==0: fill,st=GREENBG,GREEN
    elif gv%6==2: fill,st=PURPLEBG,PURPLE
    else: fill,st=TEALBG,TEAL
    n=int(v/0.5); fr=v/0.5-n
    for j in range(n):
        o.append(f'<rect x="{x}" y="{by0-(j+1)*u:.1f}" width="{bw}" height="{u-2}" rx="2.5" fill="{fill}" stroke="{st}" stroke-width="1"/>')
    if fr>0.08:
        hh=(u-2)*fr
        o.append(f'<rect x="{x}" y="{by0-(n+1)*u+(u-2-hh):.1f}" width="{bw}" height="{hh:.1f}" rx="2" fill="{fill}" stroke="{st}" stroke-width="1"/>')
    if v>=1.5:
        o.append(t(x+bw/2,by0-v/0.5*u-9,f"{v:.1f}".replace('.',','),14,st,"700","middle"))
    o.append(t(x+bw/2,by0+22,str(gv),15,INK if gv%6 else GREEN,"700" if gv%6==0 else "400","middle"))
o.append(t(bx0,by0+50,"écart entre un premier et le suivant",16,SUB))
# annotations
x6=bx0+2*(bw+gp)+bw/2
o.append(t(x6+36,by0-15.05/0.5*u+8,"6 revient 1,7 fois plus souvent que 2 ou 4",17,GREEN,"700"))
x30=bx0+14*(bw+gp)+bw/2
o.append(t(x30-10,by0-3.27/0.5*u-40,"30 dépasse 28 et 32",16,GREEN,"700","middle"))
# encart MS-6
ix,iy=1340,170
o.append(t(ix,iy-12,"Sur le MS-6",20,INK,"700"))
o.append(t(ix+45,iy+18,"6m − 1",15,PURPLE,"700","middle")); o.append(t(ix+175,iy+18,"6m + 1",15,PURPLE,"700","middle"))
cells=[(29,31),(35,37),(41,43)]
cw_,ch_=100,46
P={}
for r,(a,b) in enumerate(cells):
    yy=iy+34+r*(ch_+26)
    for c,n in enumerate((a,b)):
        xx=ix+c*130-5
        o+=tile(xx,yy,cw_,ch_,str(n),'p' if isp(n) else 'f',fs=19)
        P[n]=(xx+cw_/2,yy+ch_/2)
o.append('<defs><marker id="aq" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker></defs>')
def arr(a,b,col,lab,dx=0):
    (x1,y1),(x2,y2)=P[a],P[b]
    if a==31: # meme colonne
        o.append(f'<path d="M{x1+52},{y1} C{x1+95},{y1+20} {x2+95},{y2-20} {x2+52},{y2}" fill="none" stroke="{col}" stroke-width="2.6" marker-end="url(#aq)"/>')
        o.append(t(x1+100,(y1+y2)/2+6,lab,15,col,"700"))
    else:
        o.append(f'<line x1="{x1+(48 if x2>x1 else -48)}" y1="{y1+(0 if a==29 else 18)}" x2="{x2+(-52 if x2>x1 else 52)}" y2="{y2-(0 if a==29 else 18)}" stroke="{col}" stroke-width="2.6" marker-end="url(#aq)"/>')
        o.append(t((x1+x2)/2+dx,(y1+y2)/2-(16 if a==29 else -4),lab,16,col,"700","middle"))
arr(29,31,PURPLE,"2",0)
arr(31,37,GREEN,"6")
arr(37,41,TEAL,"4",-26)
ly=iy+34+3*(ch_+26)+12
for i,(f_,s_,lab) in enumerate([(GREENBG,GREEN,"multiple de 6 : même rayon"),(PURPLEBG,PURPLE,"6k + 2 : du rayon − au rayon +"),(TEALBG,TEAL,"6k + 4 : du rayon + au rayon −")]):
    yy=ly+i*32
    o.append(f'<rect x="{ix-5}" y="{yy}" width="26" height="20" rx="3" fill="{f_}" stroke="{s_}"/>')
    o.append(t(ix+30,yy+16,lab,15,SUB))
save('p9_ecarts_ms6.svg',o,1700)

# ======================= D. ordres de la loi et trous
W,H=1400,860
o=head(W,H,"LA LOI DU HASARD, ORDRE PAR ORDRE",
       "Une colonne du MS-6 près de x = 10⁹, longueurs en √x, constantes omises.",
       "Chaque ordre connu de la loi de variance interdit des trous plus courts.")
X0=500; U=184  # px par sqrt(x)
y=180
o.append(t(60,y+30,"Une marche",20,INK,"700"))
o.append(t(60,y+58,"au moins 4√x de long",16,SUB))
# ruban de marche : cases melees
import random
random.seed(7)
nc=int(4*U/22)
for j in range(nc):
    kind='p' if random.random()<0.34 else 'f'
    xx=X0+j*22
    if kind=='p': o.append(f'<rect x="{xx}" y="{y+14}" width="19" height="34" rx="3" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1"/>')
    else: o.append(f'<rect x="{xx}" y="{y+14}" width="19" height="34" rx="3" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
xm=X0+4*U
o.append(f'<line x1="{xm}" y1="{y}" x2="{xm}" y2="{H-70}" stroke="{GREEN}" stroke-width="2" stroke-dasharray="7 6"/>')
o.append(t(xm+8,y+8,"4√x",17,GREEN,"700"))
rows=[("Ordre de grandeur","Selberg, sous Riemann",20.7,"√x · ln x",TEAL,"Cramér : un premier dans 45 % des marches"),
      ("Terme principal","⟺ corrélation de paires forte",4.55,"√(x ln x)",ORANGE,"la loi de la partie 10 : s'arrête avant la marche"),
      ("Second ordre","à chaque hauteur : hypothèse G",1.0,"√x",PURPLE,"plus court que la marche : Brocard des rayons (partie 4)")]
for i,(a,b,L,lab,col,res) in enumerate(rows):
    yy=y+120+i*170
    o.append(t(60,yy+26,a,20,INK,"700"))
    o.append(t(60,yy+54,b,16,SUB))
    full=L*U; lim=W-60-X0
    w_=min(full,lim)
    nc=int(w_/22)
    for j in range(nc):
        o.append(f'<rect x="{X0+j*22}" y="{yy+8}" width="19" height="34" rx="3" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
    # cadre du trou
    o.append(f'<rect x="{X0-4}" y="{yy+3}" width="{nc*22+5}" height="44" rx="7" fill="none" stroke="{col}" stroke-width="2.6"/>')
    if full>lim:
        xe=X0+nc*22+1
        for dd in (0,12):
            o.append(f'<line x1="{xe-30+dd}" y1="{yy+54}" x2="{xe-14+dd}" y2="{yy-4}" stroke="{col}" stroke-width="3"/>')
        o.append(t(X0,yy+76,f"trou exclu : plus de {lab}, soit {str(L).replace('.',',')} fois √x",16,col,"700"))
    else:
        o.append(t(X0,yy+76,f"trou exclu : plus de {lab}",16,col,"700"))
    o.append(t(X0,yy+100 if full<=lim else yy+100,res,16,INK))
o.append(t(60,H-56,"Un trou de longueur L pèse L³ dans la variance ; une loi connue à P près ne voit que les trous",16,SUB))
o.append(t(60,H-28,"où L³ dépasse P. Au second ordre, P ≍ Lx, et la rencontre L² ≍ x tombe sur la marche.",16,SUB))
save('p9_ordres_trous.svg',o,1700)

# ======================= E. parite
W,H=1700,800
o=head(W,H,"LE MUR DE PARITÉ : CE QUE LE CRIBLE LAISSE PASSER",
       "Un crible ne voit un nombre qu'à travers ses petits diviseurs. Ce qui sépare un premier d'un produit",
       "de deux premiers, c'est la parité du nombre de leurs facteurs.")
o.append(t(60,190,"1.  Le MS-30 de 121 à 179, crible arrêté à 10",22,INK,"700"))
rowsn=[[121,127,131,133,137,139,143,149],[151,157,161,163,167,169,173,179]]
tw,th=108,58
for r,row in enumerate(rowsn):
    yy=230+r*150
    for c,n in enumerate(row):
        xx=60+c*(tw+10)
        if n%7==0: kind,l1,l2='h',"rayé","par 7"
        elif isp(n): kind,l1,l2='p',"1 facteur","impair"
        else: kind,l1,l2='f',"2 facteurs","pair"
        o+=tile(xx,yy,tw,th,str(n),kind,fs=20)
        col={'h':RED,'p':GREEN,'f':ORANGE}[kind]
        o.append(t(xx+tw/2,yy+th+24,l1,12,col,"700","middle"))
        o.append(t(xx+tw/2,yy+th+44,l2,12,col,"400","middle"))
L=["121 = 11², 143 = 11 × 13 et 169 = 13² n'ont aucun diviseur",
   "jusqu'à 10 : le crible les laisse passer avec les premiers.",
   "Seul les sépare le nombre de leurs facteurs, un ou deux."]
for i,l in enumerate(L): o.append(t(60,580+i*32,l,17,INK))
L=["Rayer jusqu'à √x les ferait tomber, mais Legendre monte alors",
   "au niveau x. En dessous, aucune lecture en colonnes ne",
   "distingue l'impair du pair, même en moyenne."]
for i,l in enumerate(L): o.append(t(60,690+i*32,l,17,SUB))
px=1080
o.append(t(px,190,"2.  Jusqu'à 10⁶, à égalité",22,INK,"700"))
o.append(t(px,220,"une case = 25 000 nombres",15,SUB))
def stack(x,total,inner,kind,l1,l2,l3):
    n=total/25000; ni=inner/25000; u=19; w=150; yb=700
    full=int(n)
    for j in range(full+1):
        frac=1 if j<full else n-full
        if frac<=0.02: break
        hh=(u-4)*frac; yy=yb-(j+1)*u+(u-4-hh)
        if j<round(ni): f_,s_=(GREENBG,GREEN) if kind=='p' else (PALE,ORANGE)
        else: f_,s_=("#fff",LIGHT)
        o.append(f'<rect x="{x}" y="{yy:.1f}" width="{w}" height="{hh:.1f}" rx="3" fill="{f_}" stroke="{s_}" stroke-width="1.3"/>')
    top=yb-n*u
    o.append(t(x+w/2,top-62,l1,16,INK,"700","middle"))
    o.append(t(x+w/2,top-36,l2,14,GREEN if kind=='p' else ORANGE,"700","middle"))
    o.append(t(x+w/2,top-14,l3,14,GREEN if kind=='p' else ORANGE,"400","middle"))
stack(px+20,500265,78498,'p',"impair : 500 265","dont 78 498","premiers")
stack(px+330,499735,210035,'f',"pair : 499 735","dont 210 035 produits","de deux premiers")
o.append(t(px,750,"530 d'écart sur un million : c'est tout",16,INK,"700"))
o.append(t(px,778,"ce qu'une lecture en colonnes peut voir.",16,INK,"700"))
save('p9_parite_ms30.svg',o,1700)
