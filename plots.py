import numpy as np
import matplotlib.pyplot as plt
from io import BytesIO
BLUE='#245bd4'; GREEN='#16803c'; RED='#c62828'
plt.rcParams.update({'mathtext.fontset':'cm','font.size':12,'svg.fonttype':'path'})
def phase(m,d,mode='combined',shock=False,regime=None,arrows=True,saddle=True,zoom=1.,density=15,offset=12,upto=None):
    q0=m.q0; q1=float(d['q'][d['start']]); q=q0 if regime is None else regime
    x0,y0=d['initial']; x1,y1=m.steady(q1); xf,yf=d['final']; x=d['x']; y=d['y'];
    if m.capital: x=np.r_[x0,x[:-1]]
    labor=m.tp=='TP6'; capital=m.capital; adjustment=labor or capital
    temporary=shock and d["end"] is not None
    xx=np.r_[x0,x if shock else x0] if temporary else np.r_[x0,x1,x if shock else x0]; yy=(np.r_[y0,y] if temporary else np.r_[y0,y1,y]) if shock else np.array([y0])
    if not shock: xx=np.array([x0])
    dx=max(np.ptp(xx)*.42,x0*.001 if shock else x0*.35)*zoom; dy=max(np.ptp(yy)*.28,abs(y0)*.001 if shock else abs(y0)*.25)*zoom
    lo=max(.001,min(xx)-dx); hi=max(xx)+dx; bot=min(yy)-dy; top=max(yy)+dy
    fig,ax=plt.subplots(figsize=(8,5.8)); ax.set(xlim=(lo,hi),ylim=(bot,top)); ax.spines[['top','right']].set_visible(False); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(r'$n_t$' if labor else r'$k_{t-1}$' if capital else r'$K_t$',loc='right'); ax.set_ylabel(r'$\lambda_t$' if labor else r'$q_t$' if capital else r'$C_t$',rotation=0,loc='top')
    def locus(z,p): return m.locus(z,p) if capital else ((1-m.a)*z**(-m.a)-p)/(1-m.b) if labor else m.f(z,p)-p
    def curves(p,ls,tag):
        k,_=m.steady(p); z=np.linspace(lo,hi,500)
        if mode in ('combined','horizontal'):
            if adjustment:
                if not shock or tag=='1': ax.axhline(1,color=GREEN,lw=2,ls='-')
            else: ax.plot(z,locus(z,p),color=BLUE,lw=2,ls=ls)
        if mode in ('combined','vertical'):
            if adjustment: ax.plot(z,locus(z,p),color=BLUE,lw=2,ls=ls)
            else: ax.axvline(k,color=GREEN,lw=2,ls=ls)
    if shock: curves(q0,'--','0'); curves(q1,'-','1')
    else: curves(q0,'-','')
    # Legends outside data area prevent overlapping labels.
    from matplotlib.lines import Line2D
    handles=[]
    if mode in ('combined','horizontal'): handles.append(Line2D([],[],color=GREEN if adjustment else BLUE,label=r'$\Delta n_t=0$' if labor else r'$\Delta k_t=0$' if capital else r'$\Delta K_t=0$'))
    if mode in ('combined','vertical'): handles.append(Line2D([],[],color=BLUE if adjustment else GREEN,label=r'$\Delta\lambda_t=0$' if labor else r'$\Delta q_t=0$' if capital else r'$\Delta C_t=0$'))
    if shock: handles.extend([Line2D([],[],color='gray',ls='--',label='Régime initial'),Line2D([],[],color='gray',label='Régime du choc')])
    ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False,fontsize=10)
    X,Y=np.meshgrid(np.linspace(lo,hi,density+2)[1:-1],np.linspace(bot,top,density+2)[1:-1]); k,c=m.steady(q)
    U=np.sign(Y-1) if adjustment else np.sign(locus(X,q)-Y); V=np.sign(Y-locus(X,q)) if adjustment else np.sign(k-X)
    if mode=='horizontal': V*=0
    if mode=='vertical': U*=0
    if arrows: ax.quiver(X,Y,U*(hi-lo)*.018,V*(top-bot)*.025,angles='xy',scale_units='xy',scale=1,color='0.65',alpha=.65,width=.0025,pivot='mid')
    if mode=='combined':
        if saddle and not shock:
            # Local stable eigenvector in displayed coordinates.
            if capital:
                Z,r=m.parameters(q); a=(1+r)*m.a*(1-m.a)*Z*k**(m.a-2); J=np.array([[1,1/m.psi],[a,1+r+a/m.psi]])
            elif labor:
                a=m.a*(1-m.a)*k**(-m.a-1); J=np.array([[1+a/(m.b*m.psi),1/(m.b*m.psi)],[a/m.b,1/m.b]])
            else:
                p=1+m.r(k,q); h=m.b*c*m.a*(m.a-1)*q**m.gamma*k**(m.a-2); J=np.array([[p,-1],[h*p,1-h]])
            vals,vec=np.linalg.eig(J); v=vec[:,np.argmin(abs(vals))]; z=np.linspace(lo,hi,200); ax.plot(z,c+v[1]/v[0]*(z-k),'k--',lw=1.3,alpha=.8)
        points=[('A',x0,y0)]
        if shock:
            n=len(x) if upto is None else min(len(x),upto+1); ax.plot(np.r_[x0,x[:n]],np.r_[y0,y[:n]],color=RED,lw=2.2,zorder=4)
            dates=sorted(set([0,d['start']]+([d['end']] if d['end'] is not None else [])))
            for t in dates:
                if t<n and all(abs(x[t]-p[1])>1e-7 or abs(y[t]-p[2])>1e-7 for p in points): points.append((chr(65+len(points)),x[t],y[t]))
            if upto is None and all(abs(xf-p[1])>1e-7 or abs(yf-p[2])>1e-7 for p in points): points.append((chr(65+len(points)),xf,yf))
        # Place labels in screen coordinates, avoiding points, curves and earlier labels.
        fig.canvas.draw()
        occupied=[]; pix=np.array([ax.transData.transform((p[1],p[2])) for p in points]); scale=fig.dpi/72
        z=np.linspace(lo,hi,500)
        lines=[ax.transData.transform(np.c_[z,locus(z,p)]) for p in ([q0,q1] if shock else [q0])]
        if adjustment: lines.append(ax.transData.transform(np.c_[z,np.ones_like(z)]))
        else:
            for p in ([q0,q1] if shock else [q0]):
                kk,_=m.steady(p); lines.append(ax.transData.transform([[kk,bot],[kk,top]]))
        for i,(label,k,c) in enumerate(points):
            ax.scatter(k,c,c='black',s=28,zorder=6)
            candidates=[(-offset,offset),(offset,offset),(-offset,-offset),(offset,-offset),(-offset,0),(offset,0),(0,offset),(0,-offset)]
            def score(o):
                v=pix[i]+np.array(o)*scale
                penalty=0
                for pp in list(pix)+occupied: penalty+=max(0,24-np.linalg.norm(v-pp))**2
                for line in lines:
                    a=line[:-1]; b=line[1:]; ab=b-a; u=np.clip(np.sum((v-a)*ab,axis=1)/np.maximum(np.sum(ab*ab,axis=1),1e-12),0,1); dist=np.min(np.linalg.norm(v-a-u[:,None]*ab,axis=1)); penalty+=max(0,13-dist)**2
                if not ax.bbox.contains(*v): penalty+=10000
                return penalty
            o=min(candidates,key=score); occupied.append(pix[i]+np.array(o)*scale)
            ax.annotate(label,(k,c),xytext=o,textcoords='offset points',ha='center',va='center',weight='bold',zorder=7)
        if shock:
            # Direction of the transition, one arrow per visible chronological segment.
            path=np.c_[np.r_[x0,x[:n]],np.r_[y0,y[:n]]]; pp=ax.transData.transform(path); lengths=np.linalg.norm(np.diff(pp,axis=0),axis=1); cum=np.r_[0,np.cumsum(lengths)]
            if cum[-1]>10:
                for target in np.linspace(.15,.85,3)*cum[-1]:
                    j=min(len(path)-2,max(0,np.searchsorted(cum,target)-1)); a,b=path[j:j+2]; l=lengths[j]
                    if l<1: continue
                    u=(target-cum[j])/l; v=min(.35,12/l); ax.annotate('',xy=a+min(1,u+v)*(b-a),xytext=a+max(0,u-v)*(b-a),arrowprops=dict(arrowstyle='-|>',color=RED,lw=1.8,mutation_scale=13),zorder=5)
            # Show the displacement at a visible common abscissa.
            if q0!=q1:
                zz=np.linspace(lo+.12*(hi-lo),hi-.12*(hi-lo),100); aa=locus(zz,q0); bb=locus(zz,q1); valid=np.where((np.minimum(aa,bb)>bot+.06*(top-bot))&(np.maximum(aa,bb)<top-.06*(top-bot)))[0]
                if len(valid):
                    j=valid[int(.8*(len(valid)-1))]; ax.annotate('',xy=(zz[j],bb[j]),xytext=(zz[j],aa[j]),arrowprops=dict(arrowstyle='-|>',color=BLUE,lw=1.6,mutation_scale=13),zorder=5)
                if not adjustment and abs(x1-x0)>1e-9: ax.annotate('',xy=(x1,bot+.1*(top-bot)),xytext=(x0,bot+.1*(top-bot)),arrowprops=dict(arrowstyle='-|>',color=GREEN,lw=1.6,mutation_scale=13),zorder=5)
        for k,c in [(x0,y0)]+([(x1,y1)] if shock and not temporary else []):
            ax.hlines(c,lo,k,color='.6',ls=':',lw=1); ax.vlines(k,bot,c,color='.6',ls=':',lw=1)
        def ticks(a,b,symbol):
            if not shock or temporary or abs(a-b)<1e-8: return [a],[rf'${symbol}^*$']
            return [a,b],[rf'${symbol}_0^*$',rf'${symbol}_1^*$']
        ax.set_xticks(*ticks(x0,x1,'n' if labor else 'k' if capital else 'K')); ax.set_yticks(*ticks(y0,y1,r'\lambda' if labor else 'q' if capital else 'C')); ax.tick_params(length=0,pad=8)
    fig.tight_layout(); return fig

def evolution(m,d,horizon=60):
    x,y,q=d['x'],d['y'],d['q']; x0,y0=d['initial']; labor=m.tp=='TP6'; capital=m.capital; adjustment=labor or capital; t=np.arange(-8,min(horizon,len(x)))
    if capital: x=np.r_[x0,x[:-1]]
    if capital: series=[(q,m.q0,r'$Z_t$' if m.tp=='TP5' else r'$r_t$'),(y,y0,r'$q_t$'),(x,x0,r'$k_{t-1}$'),((y-1)/m.psi,0,r'$I_t$')]
    elif labor: series=[(q,m.q0,r'$w_t$'),(y,y0,r'$\lambda_t$'),(x,x0,r'$n_t$'),((y-1)/m.psi,0,r'$\Delta n_t$')]
    else: series=[(q,m.q0,r'$G_t$'),(x,x0,r'$K_t$'),(y,y0,r'$C_t$'),(m.r(x,q),m.r(x0,m.q0),r'$r_t$'),((1-m.a)*m.f(x,q),(1-m.a)*m.f(x0,m.q0),r'$w_t$')]
    for i,(v,base,label) in enumerate(series):
        fig,ax=plt.subplots(figsize=(7,2.7)); vals=np.r_[np.full(8,base),v[:len(t)-8]]; ax.plot(t,vals,color=[BLUE,GREEN,RED,'#8055a5','#b57920'][i],lw=2,drawstyle='steps-post' if i==0 else 'default'); ax.axhline(base,color='.6',ls='--',lw=1)
        dates=sorted(set([0,d['start']]+([d['end']] if d['end'] is not None else [])))
        for j in dates: ax.axvline(j,color='.6',ls=':',lw=1)
        ax.set_xticks(dates); ax.set_ylabel(label,rotation=0,loc='top'); ax.set_xlabel('$t$',loc='right'); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); yield fig,label

def export(fig,fmt):
    b=BytesIO(); fig.savefig(b,format=fmt,dpi=300,bbox_inches='tight'); return b.getvalue()
