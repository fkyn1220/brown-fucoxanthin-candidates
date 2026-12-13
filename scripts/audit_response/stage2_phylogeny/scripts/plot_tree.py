#!/usr/bin/env python3
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import re, sys, os
# minimal newick parser
class Node:
    def __init__(self,name='',length=0.0,support=''):
        self.name=name; self.length=length; self.children=[]; self.support=support
def parse(s):
    s=s.strip().rstrip(';'); i=0
    def rec():
        nonlocal i
        node=Node()
        if s[i]=='(':
            i+=1
            while True:
                node.children.append(rec())
                if s[i]==',': i+=1; continue
                if s[i]==')': i+=1; break
            # internal label = support
            m=re.match(r'[^:,()]*',s[i:]); node.support=m.group(0); i+=len(m.group(0))
        else:
            m=re.match(r'[^:,()]*',s[i:]); node.name=m.group(0); i+=len(m.group(0))
        if i<len(s) and s[i]==':':
            i+=1; m=re.match(r'[0-9.eE+-]+',s[i:]); node.length=float(m.group(0)); i+=len(m.group(0))
        return node
    return rec()
def leaves(n):
    if not n.children: return [n]
    out=[]
    for c in n.children: out+=leaves(c)
    return out
def plot(treefile,outbase,title,note):
    root=parse(open(treefile).read())
    lv=leaves(root); y={id(n):i for i,n in enumerate(lv)}
    fig,ax=plt.subplots(figsize=(11,max(6,len(lv)*0.22)))
    def draw(n,x):
        if not n.children:
            yy=y[id(n)]
            color='red' if n.name.startswith('CAND') else ('darkorange' if n.name.startswith('SARG') else ('purple' if n.name.startswith('REF') else 'black'))
            wt='bold' if n.name.startswith(('CAND','REF','SARG')) else 'normal'
            ax.text(x+0.01,yy,n.name,va='center',fontsize=7,color=color,weight=wt)
            return yy
        ys=[]
        for c in n.children:
            cx=x+c.length
            cy=draw(c,cx)
            ax.plot([x,cx],[cy,cy],color='0.35',lw=0.8)
            ys.append(cy)
        yy=sum(ys)/len(ys)
        ax.plot([x,x],[min(ys),max(ys)],color='0.35',lw=0.8)
        if n.support:
            try:
                sup=float(n.support)
                if sup>=70: ax.text(x,yy+0.25,f'{sup:.0f}',fontsize=6,color='blue',ha='center')
            except: pass
        return yy
    draw(root,0)
    ax.set_ylim(-1,len(lv)); ax.invert_yaxis(); ax.set_yticks([])
    ax.set_xlabel('substitutions / site'); ax.set_title(title,loc='left',fontsize=11)
    fig.text(0.01,0.005,note,fontsize=7.5,wrap=True)
    for fmt in ['png','pdf']:
        fig.savefig(f'{outbase}.{fmt}',dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(outbase,len(lv),'leaves')
if __name__=='__main__':
    plot(sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4])
