"""Run with Python 3 and matplotlib. Only enumeration.pdf uses numerical data."""
from pathlib import Path
from itertools import product
from fractions import Fraction
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle, Polygon, Circle, FancyArrowPatch
from matplotlib.lines import Line2D
out = Path(__file__).resolve().parent / 'figures'
out.mkdir(exist_ok=True)
plt.rcParams.update({'text.usetex':False,'mathtext.fontset':'stix','font.family':'DejaVu Sans',
                     'font.size':12,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
ink='#193447'
teal='#00796E'
red='#BE4C26'
blue='#356598'
grey='#ADBFCA'
sea='#D1EEE7'
sand='#FCE6D8'
light='#EBF1F5'
def start(w,h):
    global f,a
    f,a=plt.subplots(figsize=(w,h))
    f.subplots_adjust(0,0,1,1)
    a.set(xlim=(0,w),ylim=(0,h),aspect='equal')
    a.axis('off')
def end(name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.03)
    plt.close(f)
def txt(x,y,s,c=ink,z=14,**kw):
    a.text(x,y,s,color=c,fontsize=z,ha='center',va='center',**kw)
def line(points,c=ink,l=1.6,style='-',z=3):
    x,y=zip(*points)
    a.plot(x,y,color=c,lw=l,ls=style,zorder=z,solid_capstyle='round')
def dot(x,y,c=ink,r=.05):
    a.add_patch(Circle((x,y),r,fc=c,ec='white',lw=.6,zorder=5))
def box(x,y,w,h,c=ink,fill='none',l=1.4,style='-',z=1):
    a.add_patch(Rectangle((x,y),w,h,fc=fill,ec=c,lw=l,ls=style,zorder=z))
def poly(p,c):
    a.add_patch(Polygon(p,closed=True,facecolor=c,edgecolor='none'))
def arrow(p,q,c=ink,rad=0,ends='-|>',l=1.5):
    a.add_patch(FancyArrowPatch(p,q,connectionstyle='arc3,rad='+str(rad),
                arrowstyle=ends,color=c,lw=l,mutation_scale=13,zorder=4))
def grid(x,y,n,m,d,c=grey):
    for i in range(n+1):line([(x+i*d,y),(x+i*d,y+m*d)],c,.7,z=2)
    for i in range(m+1):line([(x,y+i*d),(x+n*d,y+i*d)],c,.7,z=2)
def cube(x,y,d,dx,dy,top=True):
    P=[(x,y),(x+d,y),(x+d+dx,y+dy),(x+dx,y+dy)]
    T=[(u,v+d) for u,v in P]
    if top:poly(T,sea)
    line(P[:3]);line([P[2],P[3],P[0]],grey,1,'--')
    line(T+[T[0]],teal if top else ink)
    for i in range(4):line([P[i],T[i]],grey if i==3 else ink,1.3,'--' if i==3 else '-')
start(9,2.9)
for i in range(2):
    cube(.25+1.4*i,.35,1.4,.65,.62)
    dot(1.275+i*1.4,1.36,blue,.075)
line([(1.275,1.36),(2.675,1.36)],blue,2.6)
txt(2,2.67,'two top faces',teal)
pts=[(5,.5),(8.5,.5),(6.75,2.25)]
for j in range(2):
    for r in [-.26,-.13,0,.13,.26]:arrow(pts[j],pts[2],teal,r,'-',1.2)
line(pts[:2],blue,2.6)
for j,p in enumerate(pts):
    dot(*p,ink,.095)
    txt(p[0],p[1]+(.36 if j==2 else -.31),['cube 1','cube 2','exterior'][j])
end('dual')

def exact_box():
    # Edge 0 joins the cubes. From each cube one marked and four unmarked
    # faces lead outside. Success iff the top-face cochain is a gradient on D.
    q,w=4,2
    edges=[(0,1,0)]+[(j,2,int(i==0)) for j in range(2) for i in range(5)]
    good,bad=[0]*12,[0]*12
    # Independent calculation by adding the two oriented cube boundaries.
    choices=[sum((int((t+h[x]-h[y])%q!=0)<<i)
                 for i,(x,y,t) in enumerate(edges))
             for h in [(u,v,0) for u,v in product(range(q),repeat=2)]]
    for mask in range(1<<len(edges)):
        graph=[[],[],[]]
        for i,(x,y,t) in enumerate(edges):
            if mask>>i&1:
                graph[x].append((y,t))
                graph[y].append((x,-t))
        levels={}
        ok=True
        k=0
        for root in range(3):
            if root in levels:continue
            k+=1
            levels[root]=0
            stack=[root]
            while stack:
                x=stack.pop()
                for y,t in graph[x]:
                    value=(levels[x]+t)%q
                    if y not in levels:
                        levels[y]=value
                        stack.append(y)
                    elif levels[y]!=value:ok=False
        assert ok==any(mask & b == 0 for b in choices)
        j=bin(mask).count("1")
        (good if ok else bad)[j]+=q**k*w**j
    ratio=Fraction(sum(good),sum(good)+sum(bad))
    assert ratio==Fraction(79,687)
    print('2048 masks, success fraction',ratio,'weights',sum(good),sum(bad))
    return good,bad
good,bad=exact_box()
f,a=plt.subplots(figsize=(8.4,2.9))
den=sum(good)+sum(bad)
y=[100*i/den for i in good]
a.bar(range(12),y,color=teal,label='Filling exists')
a.bar(range(12),[100*i/den for i in bad],bottom=y,color='#B8CDDA',label='No filling')
a.set(xlabel='Number of missing faces',ylabel='Probability (%)',xticks=range(12),xlim=(-.6,11.6))
a.legend(frameon=False,loc='upper left')
a.text(.975,.88,r'$u_B(R)=79/687$',transform=a.transAxes,ha='right',color=ink,fontsize=15)
end('enumeration')

start(7.8,3.45)
grid(.25,.25,10,6,.49)
box(1.23,.25,2.94,2.94,teal,'none',2.6,z=3)
line([(2.7,1.72),(3.19,1.72),(3.19,2.21),(3.68,2.21),(4.17,2.21),(4.66,2.21)],red,3)
for p in [(2.7,1.72),(3.19,1.72),(3.19,2.21),(3.68,2.21),(4.17,2.21),(4.66,2.21)]:dot(*p,red,.075)
txt(2.56,1.4,'0')
txt(3.68,2.52,r'$x$',red,18)
for y,c,s in [(2.05,teal,'shell at radius 3'),(1.35,red,'open path')]:
    line([(5.46,y),(5.84,y)],c,2.8);txt(6.85,y,s,c,12)
end('shell')

start(9,2.65)
for x in [.1,4.85]:
    box(x+.1,.38,1.9,1.7,teal,sea)
    box(x+2,.38,1.9,1.7,blue if x<1 else teal,light if x<1 else sea)
    for i in range(6):
        X=x+.39+.64*i
        for j in range(3):
            Y=.62+.61*j
            if j==0:line([(X,Y),(X,Y+1.22)],grey,1)
            if i==0:line([(x+.02,Y),(x+3.98,Y)],grey,1)
            dot(X,Y,teal if i<3 or x>1 else blue,.065)
    line([(x+2,.35),(x+2,2.28)],ink,1.3,'--')
    for xx in [x+.1,x+3.9]:line([(xx,.25),(xx,2.21)],red,2.5)
    for i,s in enumerate(['$u$','$v$'] if x<1 else ['$u$',"$u'$"]):
        txt(x+1.04+1.92*i,2.42,s,ink,17)
    txt(x+2,.13,r'$U_1u,\ v$' if x<1 else r"$U_1u,\ U_1u'$",red,14)
arrow((4.2,1.22),(4.76,1.22))
end('reflection')

start(8.6,3.4)
box(.25,.2,5.2,3,blue,light)
box(1.23,.78,2.9,1.75,teal,'white',1.5,'--')
box(1.73,1.28,1.9,.75,teal,sea)
line([(2,1.62),(.8,1.62),(.8,2.83),(4.75,2.83),(4.75,1.62),(3.33,1.62)],red,2.6)
for x in [2,3.33]:dot(x,1.62,red,.08)
txt(2.67,1.65,'$F$',teal,17)
for i,(c,s) in enumerate([(blue,'buffer of width $R_0$'),(teal,'reach distance $s_0$'),(red,'connecting path')]):
    y=2.48-i*.76
    line([(5.72,y),(6.15,y)],c,2.2,'--' if i==1 else '-')
    txt(7.35,y,s,c,13)
end('buffer')

start(8.9,3)
for i,(x,y,w,h) in enumerate([(.32,.32,5.76,2.4),(.32,.32,3.84,2.4),(.32,.56,1.92,1.92),(.8,1.04,.96,.96),(1.04,1.28,.48,.48)]):
    c=[ink,blue,teal,red,ink][i]
    box(x,y,w,h,c,[light,'#D1E1F1',sea,sand,'white'][i],1.7,z=i+1)
    txt(6.62,2.59-i*.54,[r'$W_0$',r'$Q_3$',r'$Q_2$',r'$Q_1$',r'$F$'][i],c,16)
    txt(7.94,2.59-i*.54,['24 by 10','16 by 10','8 by 8','4 by 4','2 by 2'][i],c,13)
line([(3.2,.32),(3.2,2.72)],ink,1.25,'--',7)
end('dyadic')

start(8.6,3.1)
grid(.4,.44,9,4,.54)
ys=[2,2,3,3,2,1,2,2,2,2]
for i,j in enumerate(ys):
    x=.4+.54*i
    arrow((x,.09),(x,2.99),blue,0,'->',1.1)
    dot(x,.44+.54*j,red,.106)
line([(.4+.54*i,.44+.54*j) for i,j in enumerate(ys)],red,1.7,'--')
box(6.25,.85,1.38,1.38,grey)
for i in range(2):
    for j in range(2):dot(6.25+i*1.38,.85+j*1.38,red if i==j else ink,.115)
line([(6.25,.85),(7.63,2.23)],red,1.8,'--')
txt(6.94,.35,'one square')
end('wall')

start(9,3.25)
box(.85,.54,3.84,2.16,ink,light)
for j in range(4):line([(.85,j*.72+.54),(4.69,j*.72+.54)],ink)
for j in range(4):line([(.85+j*1.28,.54),(.85+j*1.28,2.7)],ink)
for i,c in enumerate([red,teal]):
    box(.42+i*1.28,.88,2.14,1.48,c,'none',2.1,'--',4)
    box(.85+i*1.28,1.26,1.28,.72,c,sand if i==0 else sea,2,z=4)
txt(2.77,3,'periodic cross section')
cube(5.99,.35,1.72,.91,.63,False)
poly([(5.99,.35),(7.71,.35),(7.71,2.07),(5.99,2.07)],sea)
poly([(7.71,.35),(8.62,.98),(8.62,2.7),(7.71,2.07)],light)
line([(5.99,2.07),(7.71,2.07),(8.62,2.7),(6.9,2.7),(5.99,2.07)],red,2.7)
txt(7.28,3,'common boundary',red)
end('tiling')

start(8.6,3.0)
box(.28,1.48,3.55,.25,teal,sea,1.8)
dot(3.83,1.605,ink,.085)
points=[(3.08,.79),(4.58,.79),(4.58,2.42),(3.08,2.42)]
for i,p in enumerate(points):
    dot(*p,red,.08)
    arrow(p,points[(i+1)%4],red,l=2)
txt(1.54,2.17,'half-plane',teal)
txt(1.54,.86,'normal section')
txt(5.03,1.6,'$u$',red,18)
line([(5.7,1.5),(8.38,1.5)],ink,1.7)
for i in range(9):dot(5.85+.3*i,1.5)
box(6.45,.68,1.2,1.64,blue,'none',1.5,'--')
line([(6.15,1.5),(6.45,1.5)],red,4)
txt(7.05,2.62,'padded hull',blue)
txt(6.13,.34,'mark',red)
arrow((6.13,.58),(6.29,1.35),red)
end('witness')

start(8.8,3.25)
box(1.07,.22,4.95,2.78,blue,light,1.6)
box(3.22,1.02,1.55,1.24,teal,sea,2)
grid(.32,.38,13,5,.49)
paths=[[(0,2),(1,2),(2,2),(2,3),(3,3),(4,3),(4,4)],[(2,2),(3,2),(3,1)],[(13,4),(12,4),(11,4),(11,3)]]
edges=set()
def pt(p):return (.32+.49*p[0],.38+.49*p[1])
for path in paths:
    line(list(map(pt,path)),red,2.7)
    for x,y in zip(path,path[1:]):edges.add(tuple(sorted((x,y))))
# Show all closed exterior bonds too. Only the interior is left partially unknown.
for xx in range(14):
    for yy in range(6):
        for dx,dy in [(1,0),(0,1)]:
            if xx+dx>13 or yy+dy>5:continue
            u,v=(xx,yy),(xx+dx,yy+dy)
            if (u,v) in edges:continue
            X,Y=pt((xx+.5*dx,yy+.5*dy))
            if X<1.07 or X>6.02:
                line([(X-.066*dy,Y-.066*dx),(X+.066*dy,Y+.066*dx)],ink,1.5)
for u in set(sum(paths,[])):
    x,y=u
    for v in [(x+1,y),(x-1,y),(x,y+1),(x,y-1)]:
        if not(0<=v[0]<=13 and 0<=v[1]<=5) or tuple(sorted((u,v))) in edges:continue
        xx,yy=pt(((x+v[0])/2,(y+v[1])/2))
        dx,dy=.075*(v[1]-y),.075*(v[0]-x)
        line([(xx-dx,yy-dy),(xx+dx,yy+dy)],ink,2)
for u in set(sum(paths,[])):dot(*pt(u),red,.066)
txt(3.99,1.61,'$J$',teal,18,bbox=dict(fc=sea,ec='none',pad=1))
txt(5.5,.79,'$T$',blue,17,bbox=dict(fc=light,ec='none',pad=1))
for i,(c,s) in enumerate([(red,'open'),(ink,'closed'),(grey,'unqueried')]):
    y=2.38-i*.74
    line([(7,y),(7.41,y)],grey if i==1 else c,1.8)
    if i==1:line([(7.2,y-.10),(7.2,y+.10)],ink,2)
    txt(8.08,y,s,ink,12)
end('exploration')

start(9,3.5)
line([(.84,3.28),(.84,.78),(8.76,.78)],ink,1.6)
for x in [2.57,5.85]:
    box(x-.49,.29,2.73,.98,blue,light)
    box(x-.25,.53,2.25,.5,teal,sea)
    line([(x,.78),(x+1.75,.78)],red,3.6)
box(.35,1.92,.98,1.49,blue,light)
box(.59,2.16,.5,1.01,teal,sea)
line([(.84,2.41),(.84,2.92)],red,3.6)
for x,y,d,s in [(.84,1.69,1.73,'$g_0$'),(2.57,1.69,1.75,r'$\ell$'),(4.32,1.69,1.53,'$g_0$')]:
    arrow((x,y),(x+d,y),ink,0,'<->',1.15)
    txt(x+d/2,y+.29,s,ink,16)
for i,(c,s) in enumerate([(red,'interval'),(teal,'test set'),(blue,'tube')]):
    x=2.32+2.32*i
    line([(x,2.93),(x+.49,2.93)],c,2.7)
    txt(x+1.08,2.93,s,c)
end('intervals')

if __name__ == "__main__":
    import resource, sys
    peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("Peak RSS in MiB",peak/(1024**2 if sys.platform=="darwin" else 1024))
