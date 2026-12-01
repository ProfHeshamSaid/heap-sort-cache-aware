import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Liberation Serif'],'mathtext.fontset':'stix','font.size':8})
class N:
    def __init__(s,k): s.k=k; s.d=0; s.ch=[]   # ch: leftmost (highest degree) first
def link(y,z): z.ch.insert(0,y); z.d+=1
def union(roots, other):
    h=sorted(roots+other,key=lambda t:t.d)  # merge by degree (stable)
    i=0
    while i+1<len(h):
        x,nx=h[i],h[i+1]
        if x.d!=nx.d or (i+2<len(h) and h[i+2].d==x.d): i+=1; continue
        if x.k<=nx.k: link(nx,x); h.pop(i+1)
        else: link(x,nx); h.pop(i)
    return h
def extract(h):
    m=min(h,key=lambda t:t.k); h=[t for t in h if t is not m]
    return m, union(h, list(reversed(m.ch)))
keys=[37,12,41,28,6,77,25,33,18,52,8,14,29]
H=[]
for k in keys: H=union(H,[N(k)])
def width(t): return max(1,sum(width(c) for c in t.ch))
def draw(ax,t,x0,y,hl=None,pos=None):
    w=width(t); cx=x0+w/2
    if t.ch:
        xs=x0
        for c in t.ch:
            cw=width(c); ccx=xs+cw/2
            ax.plot([cx,ccx],[y,y-1],color='#555555',lw=0.9,zorder=1)
            draw(ax,c,xs,y-1,hl); xs+=cw
    fc = '#257de0' if t is hl else 'white'; tc='white' if t is hl else 'black'
    ax.add_patch(plt.Circle((cx,y),0.32,fc=fc,ec='black',lw=0.9,zorder=2))
    ax.text(cx,y,str(t.k),ha='center',va='center',fontsize=7.5,color=tc,zorder=3)
    return cx
def panel(ax,H,title,hl=None):
    x=0; tops=[]
    for t in H:
        cx=draw(ax,t,x,0,hl); tops.append(cx)
        ax.text(cx,0.62,f'$B_{{{t.d}}}$',ha='center',fontsize=8)
        x+=width(t)+0.6
    ax.annotate('',xy=(tops[0]-0.45,0),xytext=(tops[0]-1.2,0),arrowprops=dict(arrowstyle='->',lw=0.9))
    ax.text(tops[0]-1.25,0.0,'head[$H$]',ha='right',va='center',fontsize=7.5)
    for a,b in zip(tops,tops[1:]):
        ax.annotate('',xy=(b-0.34,0),xytext=(a+0.34,0),arrowprops=dict(arrowstyle='->',lw=0.7,color='#555555',linestyle='--'))
    ax.set_xlim(-3.2,x); ax.set_ylim(-3.6,1.1); ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(title,fontsize=8.5,loc='left')
mn=min(H,key=lambda t:t.k)
fig,axs=plt.subplots(2,1,figsize=(3.5,3.6))
panel(axs[0],H,f'(a) $H$ after inserting {len(keys)} keys ($n=13=1101_2$)',hl=mn)
m,H2=extract(H)
panel(axs[1],H2,f'(b) $H$ after EXTRACT-MIN returns {m.k} ($n=12=1100_2$)')
plt.tight_layout(h_pad=0.4)
plt.savefig('fig1_binomial_heap.png',dpi=600)
print([ (t.d,t.k) for t in H],[(t.d,t.k) for t in H2])
