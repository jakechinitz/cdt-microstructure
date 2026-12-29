from changes import alter as first
from second import improve
def alter(s,p,version):
 s=first(s,p,version)
 if version.endswith('a'):return s
 return improve(s,p,version)
