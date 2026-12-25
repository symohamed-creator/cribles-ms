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
    subprocess.run(['rsvg-convert','-w',str(w),OUT+name,'-o','/tmp/p10/'+name.replace('.svg','.png')])


import numpy as np, json
M=np.load('/home/claude/baby/p910/M.npy'); Pm=np.load('/home/claude/baby/p910/P.npy')
C=[1,7,11,13,17,19,23,29]
def gard(a,b,N=30):
    m=N//math.gcd(b-a,N); return m
# ======================= 1. regle du gardien MS-30
W,H=1700,850
o=head(W,H,"LA RÈGLE DU GARDIEN SUR LE MS-30",
       "Covariance des comptes de deux colonnes, divisée par leur moyenne, en millièmes : 102 880 blocs de 9 720 entiers vers 1,5·10⁹.")
o.append(t(60,170,"1.  Qui parle à qui ?",22,INK,"700"))
o.append(t(60,198,"Deux colonnes se répondent si un seul gardien les sépare",15,SUB))
cx,cy,R=330,470,215
pos={}
for k,c in enumerate(C):
    a_=2*math.pi*k/8-math.pi/2; pos[c]=(cx+R*math.cos(a_),cy+R*math.sin(a_))
tc={3:PURPLE,5:ORANGE}
for i,a in enumerate(C):
    for j,b in enumerate(C):
        if j<=i: continue
        m=gard(a,b)
        if m in (3,5):
            (x1,y1),(x2,y2)=pos[a],pos[b]
            o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{tc[m]}" stroke-width="{4.2 if m==3 else 2.4}" stroke-opacity="0.85"/>')
for c in C:
    x,y=pos[c]; o+=tile(x-40,y-26,80,52,str(c),'p',fs=21)
mv={q:np.mean([M[i,j] for i in range(8) for j in range(8) if i!=j and gard(C[i],C[j])==q])*1000 for q in (3,5)}
m0=np.mean([M[i,j] for i in range(8) for j in range(8) if i!=j and gard(C[i],C[j]) not in (3,5)])*1000
ly=740
o.append(f'<line x1="60" y1="{ly-7}" x2="100" y2="{ly-7}" stroke="{PURPLE}" stroke-width="5"/>')
o.append(t(110,ly,f"cousines par 3 : prévu −26, mesuré {mv[3]:.0f}".replace('-','−'),15,SUB))
o.append(f'<line x1="60" y1="{ly+29}" x2="100" y2="{ly+29}" stroke="{ORANGE}" stroke-width="3"/>')
o.append(t(110,ly+36,f"cousines par 5 : prévu −19, mesuré {mv[5]:.0f}".replace('-','−'),15,SUB))
o.append(t(60,ly+72,f"deux gardiens : prévu 0, mesuré {m0:.1f}".replace('.',',').replace('-','−'),15,SUB))
# matrice
px,py=760,230; cs=96; ch=62
o.append(t(px-50,170,"2.  La matrice, case par case",22,INK,"700"))
o.append(t(px-50,198,"Dans chaque case : mesuré (prévu)",15,SUB))
for j,b in enumerate(C):
    o+=tile(px+60+j*cs,py,cs-8,40,str(b),'p',fs=17)
for i,a in enumerate(C):
    yy=py+52+i*ch
    o+=tile(px,yy,52,ch-8,str(a),'p',fs=17)
    for j,b in enumerate(C):
        xx=px+60+j*cs
        if i==j:
            o.append(f'<rect x="{xx}" y="{yy}" width="{cs-8}" height="{ch-8}" rx="6" fill="#e7f5ff" stroke="{BLUE}" stroke-width="1.6"/>')
            continue
        m=gard(a,b); v=M[i,j]*1000; p=Pm[i,j]*1000
        if m==3: f_,s_=PURPLEBG,PURPLE
        elif m==5: f_,s_=ORANGEBG,ORANGE
        else: f_,s_=PALE,LIGHT
        o.append(f'<rect x="{xx}" y="{yy}" width="{cs-8}" height="{ch-8}" rx="6" fill="{f_}" stroke="{s_}" stroke-width="1.4"/>')
        col=s_ if m in (3,5) else GREY
        o.append(t(xx+(cs-8)/2,yy+25,f"{v:.0f}".replace('-','−'),15,col,"700","middle"))
        o.append(t(xx+(cs-8)/2,yy+44,f"({p:.0f})".replace('-','−'),11,col,"400","middle"))
o.append(t(px,py+52+8*ch+28,"Sur la diagonale, la variance de chaque colonne : 0,58 fois la moyenne, moins que le hasard.",15,SUB))
save('p10_gardien_ms30.svg',o,1700)

# ======================= 2. MS-210 par ses gardiens
W,H=1260,800
o=head(W,H,"LE MS-210 VU PAR SES TROIS GARDIENS",
       "Chaque colonne est une position des roues de 3, 5 et 7.",
       "La colonne 1 ne parle qu'aux colonnes alignées avec elle.")
cols=[(r3,r5) for r3 in (1,2) for r5 in (1,2,3,4)]
def crt(r3,r5,r7):
    for n in range(1,210):
        if n%2==1 and n%3==r3 and n%5==r5 and n%7==r7: return n
gx,gy=170,265; cw,chh=126,58
for j,(r3,r5) in enumerate(cols):
    o.append(t(gx+j*cw+(cw-10)/2,gy-46,f"mod 3 : {r3}",13,PURPLE,"700","middle"))
    o.append(t(gx+j*cw+(cw-10)/2,gy-22,f"mod 5 : {r5}",13,ORANGE,"700","middle"))
for i,r7 in enumerate(range(1,7)):
    yy=gy+i*(chh+10)
    o.append(t(gx-24,yy+chh/2+6,f"mod 7 : {r7}",13,TEAL,"700","end"))
    for j,(r3,r5) in enumerate(cols):
        n=crt(r3,r5,r7); xx=gx+j*cw
        d=(r3!=1)+(r5!=1)+(r7!=1)
        if d==0: o+=tile(xx,yy,cw-10,chh,str(n),'c',fs=20)
        elif d==1:
            col=PURPLE if r3!=1 else (ORANGE if r5!=1 else TEAL)
            bg=PURPLEBG if r3!=1 else (ORANGEBG if r5!=1 else TEALBG)
            o.append(f'<rect x="{xx}" y="{yy}" width="{cw-10}" height="{chh}" rx="6" fill="{bg}" stroke="{col}" stroke-width="2"/>')
            o.append(t(xx+(cw-10)/2,yy+chh/2+7,str(n),20,col,"700","middle"))
        else:
            o.append(f'<rect x="{xx}" y="{yy}" width="{cw-10}" height="{chh}" rx="6" fill="{PALE}" stroke="{LIGHT}" stroke-width="1"/>')
            o.append(t(xx+(cw-10)/2,yy+chh/2+7,str(n),18,GREY,"400","middle"))
lx=60; ly=gy+6*(chh+10)+36
for i,(col,bg,s_) in enumerate([(BLUE,"#e7f5ff","la colonne 1"),(PURPLE,PURPLEBG,"1 cousine par 3"),(ORANGE,ORANGEBG,"3 cousines par 5"),(TEAL,TEALBG,"5 cousines par 7")]):
    xx=lx+i*292
    o.append(f'<rect x="{xx}" y="{ly}" width="30" height="22" rx="4" fill="{bg}" stroke="{col}" stroke-width="1.6"/>')
    o.append(t(xx+40,ly+18,s_,15,SUB))
o.append(t(lx,ly+60,"Les 38 autres diffèrent de la colonne 1 par deux gardiens ou plus : la règle y est nulle.",15,INK))
save('p10_ms210_gardiens.svg',o,1260)

# ======================= 3. densite
W,H=1600,860
o=head(W,H,"LA RÈGLE DU GARDIEN, DU CRIBLE JUSQU'AUX PREMIERS",
       "Entiers sans facteur premier ≤ z, de 10⁹ à 5·10⁹ : covariance mesurée ÷ prévue, quand z monte jusqu'à √x.")
st=[("10³",0.992,0.994,0.0811),("3·10³",0.994,1.003,0.0706),("10⁴",1.003,0.989,0.0600),("2·10⁴",1.006,0.961,0.0541),("4·10⁴",1.004,0.917,0.0484),("√x",1.006,0.921,0.0460)]
x0,dx=420,205
o.append(t(60,215,"Ce qui survit",17,INK,"700")); o.append(t(60,241,"sur 10 survivants :",15,SUB))
o.append(t(60,267,"premiers en vert",15,GREEN)); o.append(t(60,291,"faux amis en gris",15,GREY))
o.append(f'<rect x="{x0+5*dx-100}" y="150" width="200" height="{H-190}" rx="12" fill="{GREENBG}" opacity="0.45"/>')
for k,(z,a_,b_,d) in enumerate(st):
    x=x0+k*dx
    o.append(t(x,175,f"z = {z}",17,INK,"700","middle"))
    npr=min(10,round(10*0.0460/d))
    for j in range(10):
        xx=x-82+(j%5)*33; yy=200+(j//5)*42
        if j<npr: o.append(f'<rect x="{xx}" y="{yy}" width="29" height="36" rx="4" fill="{GREENBG}" stroke="{GREEN}" stroke-width="1.2"/>')
        else: o.append(f'<rect x="{xx}" y="{yy}" width="29" height="36" rx="4" fill="{PALE}" stroke="{LIGHT}" stroke-width="1.2"/>')
o.append(t(x0+5*dx,H-52,"vrais premiers",16,GREEN,"700","middle"))
def track(y0,vals,col,bg,l1,l2,sc):
    o.append(f'<line x1="{x0-100}" y1="{y0}" x2="{x0+5*dx+100}" y2="{y0}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="6 5"/>')
    o.append(t(x0+5*dx+108,y0+6,"1",15,INK,"700"))
    o.append(t(60,y0-6,l1,16,col,"700")); o.append(t(60,y0+20,l2,16,col,"700"))
    pts=[]
    for k,v in enumerate(vals):
        x=x0+k*dx; y=y0-(v-1)*sc; pts.append((x,y))
    o.append(f'<polyline points="{" ".join(f"{x:.0f},{y:.0f}" for x,y in pts)}" fill="none" stroke="{col}" stroke-width="2.4" stroke-opacity="0.6"/>')
    for (x,y),v in zip(pts,vals):
        o.append(f'<rect x="{x-50}" y="{y-19:.1f}" width="100" height="38" rx="7" fill="{bg}" stroke="{col}" stroke-width="2"/>')
        o.append(t(x,y+6,f"{v:.3f}".replace('.',','),15,col,"700","middle"))
track(400,[s_[1] for s_ in st],BLUE,"#e7f5ff","rapporté à la","densité réelle",1500)
track(540,[s_[2] for s_ in st],ORANGE,ORANGEBG,"rapporté à V(z),","modèle de Mertens",1500)
o.append(t(60,H-90,"Rapportée à la densité réelle des survivants, la règle reste à 1 : la formule des",15,SUB))
o.append(t(60,H-62,"premiers est le bout d'une loi continue en z, sans marche à z = √x.",15,SUB))
save('p10_densite_ms.svg',o,1600)

# ======================= 4. triplets et jumeaux
W,H=1700,700
o=head(W,H,"AU-DELÀ DE DEUX COLONNES",
       "Prévu sous Hardy–Littlewood, mesuré sur les vrais premiers du MS-30.")
o.append(t(60,170,"1.  Trois colonnes à la fois",22,INK,"700"))
o.append(t(60,198,"troisième cumulant κ de quelques triplets : prévu en gris, mesuré en violet",15,SUB))
Pj=json.load(open('/home/claude/baby/pistes5/pred30_300.json'))['T']; Mj=json.load(open('/home/claude/baby/pistes5/mes30_300.json'))['T']
ex=['1 7 17','1 11 13','1 7 13','1 7 11']
for k,key in enumerate(ex):
    a,b,c=key.split(); bx=60+(k%2)*390; by=250+(k//2)*210
    pts=[(bx+40,by+130),(bx+260,by+130),(bx+150,by+10)]
    o.append(f'<polygon points="{" ".join(f"{x+30},{y+20}" for x,y in pts)}" fill="none" stroke="{PURPLE}" stroke-width="2.4" stroke-opacity="0.7"/>')
    for (x,y),n in zip(pts,(a,b,c)): o+=tile(x,y,62,42,n,'p',fs=18)
    p=Pj[key]; m=Mj[key][0]
    o.append(t(bx+180,by+100,f"{p:.3f}".replace('.',',').replace('-','−'),14,SUB,"400","middle"))
    o.append(t(bx+180,by+120,f"{m:.3f}".replace('.',',').replace('-','−'),14,PURPLE,"700","middle"))
o.append(t(60,H-30,"Sur les 56 triplets, de 10⁹ à 1,2·10¹¹ : 1,000 ± 0,017 fois la prévision.",15,INK,"700"))
px=900
o.append(t(px,170,"2.  Les jumeaux ont leur règle",22,INK,"700"))
o.append(t(px,198,"colonnes de jumeaux cousines par 5, de 1 à 40 milliards",15,SUB))
for k,(a,b,p,m,e) in enumerate([("11","17","−0,364","−0,365","0,019"),("11","29","−0,495","−0,502","0,013")]):
    yy=270+k*170
    o+=tile(px,yy,90,56,a,'p',fs=22); o+=tile(px+250,yy,90,56,b,'p',fs=22)
    o.append(f'<line x1="{px+92}" y1="{yy+28}" x2="{px+248}" y2="{yy+28}" stroke="{ORANGE}" stroke-width="4"/>')
    o.append(t(px+170,yy+18,"par 5",14,ORANGE,"700","middle"))
    o.append(t(px+380,yy+22,f"prévu {p}",16,SUB))
    o.append(t(px+380,yy+50,f"mesuré {m} ± {e}",16,ORANGE,"700"))
o.append(t(px,620,"Un premier ôte deux restes aux jumeaux : pôle double,",15,INK))
o.append(t(px,648,"la règle des premiers multipliée par ln H ÷ ln x.",15,INK))
save('p10_cumulants.svg',o,1700)

# ======================= 5. casiers de Legendre
W,H=1500,820
o=head(W,H,"LA LOI DE LEGENDRE : L'AMPLITUDE EN QUATRE CASIERS",
       "Amplitude A du terme en J, en unités de L(1, ψ) ÷ q√q, pour des gardiens q ≡ 1 (mod 4). Une case = 0,05.")
cas=[((0,0),"ni 2 ni 3",0.29,["5","29","53"],("101",0.27,0.33)),
     ((1,0),"2 seul",0.33,["17","41","89"],("113",0.36,0.34)),
     ((0,1),"3 seul",1.01,["13","37","61"],("109",1.04,1.08)),
     ((1,1),"2 et 3",1.35,["73"],("97",1.39,1.42))]
o.append(t(420,175,"2 n'est pas un carré modulo q",16,INK,"700","middle")); o.append(t(1060,175,"2 est un carré modulo q",16,INK,"700","middle"))
for (cx_,ry),lab,A,qs,bl in cas:
    x=120+cx_*640; y=200+(1-ry)*290
    o.append(f'<rect x="{x}" y="{y}" width="600" height="270" rx="14" fill="#fff" stroke="{LIGHT}" stroke-width="1.6"/>')
    o.append(t(x+20,y+36,lab,18,INK,"700"))
    o.append(t(x+20,y+70,f"A = {A:.2f}".replace('.',','),26,PURPLE,"700"))
    n=round(A/0.05)
    for j in range(n):
        o.append(f'<rect x="{x+20+j*20}" y="{y+225}" width="16" height="26" rx="3" fill="{PURPLEBG}" stroke="{PURPLE}" stroke-width="1"/>')
    o.append(t(x+20,y+112,"gardiens calculés :",14,SUB))
    for k,q in enumerate(qs): o+=tile(x+20+k*86,y+124,76,44,q,'p',fs=18)
    q,pr,ca=bl
    xx=x+330
    o.append(t(xx,y+112,"prédit à l'aveugle :",14,SUB))
    o.append(f'<rect x="{xx}" y="{y+124}" width="76" height="44" rx="6" fill="#fff" stroke="{GREEN}" stroke-width="2" stroke-dasharray="5 4"/>')
    o.append(t(xx+38,y+152,q,18,GREEN,"700","middle"))
    o.append(t(xx+90,y+142,f"prédit {pr:.2f}".replace('.',','),14,SUB))
    o.append(t(xx+90,y+164,f"calculé {ca:.2f}".replace('.',','),14,PURPLE,"700"))
o.append(t(64,345,"3 est",14,INK,"700","middle")); o.append(t(64,366,"un carré",14,INK,"700","middle"))
o.append(t(64,635,"3 n'est",14,INK,"700","middle")); o.append(t(64,656,"pas un carré",14,INK,"700","middle"))
save('p10_legendre_casiers.svg',o,1500)
