"""Small vector chart. Each mark is a snapshot, not an independent experiment."""
from score import *
def make():
    data=read(work/'scores.json')['results']
    data['space_B_odd']=read(work/'phase_scores.json')['results']['B_odd']
    items=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="748" viewBox="0 0 1120 748">','<rect width="1120" height="748" fill="#f8f9f5"/>']
    def txt(x,y,body,size=18,bold=400,color='#16363a',anchor="start"):
        items.append(f'<text x="{x}" y="{y}" font-weight="{bold}" font-size="{size}" font-family="Segoe UI,Arial,sans-serif" text-anchor="{anchor}" fill="{color}">{body}</text>')
    def line(x,y,u,v,col='#d1dad6',w=1):
        items.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{col}" stroke-width="{w}"/>')
    txt(40,48,'Can the detector distinguish the planted patterns?',30,650)
    txt(40,83,'Six held-out snapshots from two lineages. Opposite edits are compared on the same geometry.',18)
    for r,key in enumerate(['time_FEM','space_B_odd']):
        Z=data[key]
        R=np.array(Z['raw'])[2:]
        top=151+260*r
        txt(40,top,['Spatial probe response','4D magnetic response'][r],22,600)
        arr=[]
        for i in (0,1):
            arr.append(np.stack([1000*R[:,j,i] for j in (i,1-i,2,3)]))
        m=max(1.5,float(np.ceil(2*np.max(np.abs(arr))))/2)
        for i,x in enumerate([260,695]):
            def px(q):return x+180+q*180/m
            txt(x+180,top,['Plus channel','Cross channel'][i],17,600,anchor='middle')
            for p in [-m,-m/2,0.,m/2,m]:
                line(px(p),top+41,px(p),top+205,'#93a7a0' if p==0 else '#d2dcd3',2 if p==0 else 1)
                txt(px(p),top+31,f'{p:g}',14,400,'#436365','middle')
            for j in range(4):
                y=top+65+j*40
                if not i:txt(40,y+6,['Matching input','Other polarization','Trace drive','Random drive'][j],17)
                line(x,y,x+360,y,'#e2e6df')
                for a,v in enumerate(arr[i][j]):
                    col=['#027777','#ba521a'][a%2]
                    xx=px(v);yy=y+(-6 if not a%2 else 6)
                    items.append(f'<circle cx="{xx}" cy="{yy}" r="5.5" fill="{col}" stroke="white" stroke-width="1.1"/>')
    txt(40,673,'A clean detector reads positive on the matching input and near zero on the others. Raw readings multiplied by 1,000.',17)
    txt(40,710,'Parent 312558',16,650,'#027777')
    txt(195,710,'Parent 332639',16,650,'#ba521a')
    txt(385,710,'Each panel uses its own scale. The four-dimensional input also varies in space.',16)
    p=work/'Calibration.svg';r=('\n'.join(items)+'\n</svg>\n').encode()
    if p.exists():assert p.read_bytes()==r
    else:
        with p.open('xb') as f:f.write(r)
if __name__=='__main__':make()
