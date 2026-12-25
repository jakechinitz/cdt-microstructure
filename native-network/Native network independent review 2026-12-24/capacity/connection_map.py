"""Read every source line, map headings and derive a reproducible full-text topic concordance."""
import re,hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
source=here.parents[2]/'01 Current Papers/Full/Entropic Scalar EFT.tex'
raw=source.read_bytes()
f=raw.decode('utf-8-sig').splitlines(keepends=True)
groups={
'pair':r'pair(?:ed|ing|s)?\b|two.face|two.bond|switch|swap|reconnect|rewir|repai[r]|re.match|recoupl',
'port':r'primitive|matching|mismatch|port[s]?\b|single.copy|exclusion|injectiv|fusion|routing|tetrahed',
'mark':r'matter|mark(?:ed|s)?\b|defect|commit|occupation|response motif|carri(?:er|es)|orbital',
'history':r'record|histor|reset|renew|fresh|complementary|discard|decoher|which.path|export|past[s]?\b|interfer',
'coherence':r'coher|unitar|isometr|dilation|reversib|involut|intertwin|adjoint|gram kernel',
'clock':r'proper.time|duration|clock|lapse|normal deformation|refoliat|rigging|constraint|balance|ward identit',
'frame':r'orientation|gauge|gauss|frame|phase|relabel|symmetr|permutation',
'metric':r'geometry|curvature|metric|angular|incidence|gluing|boundary|action|continuity|source|conserv',
'status':r'open\b|leave|remain|require|supplied|specif|select|excluded|assum|independent|not (?:a |the )?(?:prove|fix|determin|deriv|select)|conditional'
}
terms={key:re.compile(pattern,re.I) for key,pattern in groups.items()}
head=re.compile(r'^\\(section|subsection|subsubsection|paragraph)\*?\{(.*)')
blocks=[];headers={};sep=[0]
for j,line in enumerate(f):
    m=head.match(line)
    if m:headers[j]=m.groups()
    if j and (m or not line.strip() and f[j-1].strip() or j-sep[-1]>=25):sep.append(j)
sep.append(len(f))
unit='Front';sub='';counts={};toc=[]
for start,end in zip(sep,sep[1:]):
    if start in headers:
        level,title=headers[start];title=title.strip().rstrip('}')
        if level=='section':unit=title;sub=''
        if level=='subsection':sub=title
        toc.append((start+1,level,title))
    s=''.join(f[start:end])
    tags={k:len(regex.findall(s)) for k,regex in terms.items()}
    counts.setdefault(unit,[]).append(end-start)
    blocks.append((start+1,end,unit,sub,tags,s))
assert ''.join(r[-1] for r in blocks)==''.join(f)
if __name__=='__main__':
    print('Full source SHA256',hashlib.sha256(raw).hexdigest())
    print(len(f),'lines',len(''.join(f).split()),'whitespace tokens',len(blocks),'blocks',len(toc),'headings')
    print('Current source line numbering. Automatic concordance, not an interpretation.')
    print('First\tLast\tSection\tSubsection\tTopic occurrences\tSource sample')
    for i,j,u,v,t,s in blocks:
        print(i,j,u[:88],v[:88],','.join(k+'='+str(x) for k,x in t.items() if x),' '.join(s.split())[:235],sep='\t')
