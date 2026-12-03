import os,sys,json,subprocess,resource
from pathlib import Path
resource.setrlimit(resource.RLIMIT_FSIZE,(4*1024**2,4*1024**2))
resource.setrlimit(resource.RLIMIT_AS,(1500*1024**2,1500*1024**2))
resource.setrlimit(resource.RLIMIT_NOFILE,(128,128))
os.chdir('/candidate')
p=json.load(open('shared/problema_p2_public.json'))
for e in p['optimization']['epsilon_candidates']:
    policy=e['policy']; target='/out/'+policy+'.json'
    try:
        with open('/out/'+policy+'.log','w') as f:
            r=subprocess.run([sys.executable,'solve.py','--epsilon',str(e['epsilon_FWIT']),'--output',target],stdout=f,stderr=subprocess.STDOUT,timeout=12)
        record={'returncode':r.returncode}
    except subprocess.TimeoutExpired:record={'timeout':True}
    except Exception as exc:record={'error':str(exc)}
    Path('/out/'+policy+'.status').write_text(json.dumps(record))
