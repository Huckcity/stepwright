#!/bin/sh
# quick comparison of stepwright vs OCCT reference for a list of files
BIN=${BIN:-./target/release/stepwright}
for f in "$@"; do $BIN "$f" -q --report /tmp/sw_q.json $SWARGS 2>&1 | tail -2; python3 -c "
import json,sys;r=json.load(open('/tmp/sw_q.json'));ref=json.load(open('bench/ref/'+sys.argv[1].split('/')[-1]+'.json'))
V=sum(i['volume'] for i in r['instances'] if i['kind']=='solid');A=sum(i['area'] for i in r['instances'])
ns=sum(1 for i in r['instances'] if i['kind']=='solid')
be=sum(i['boundary_edges']+i['bad_edges'] for i in r['instances'] if i['kind']=='solid')
RA=ref['solid_area']+ref['free_area']
print('%-42s fail=%3d sol=%d/%d dV=%+.1e dA=%+.1e open=%4d t=%.2f' % (sys.argv[1].split('/')[-1][:42], r['failed_faces'], ns, ref.get('n_solids',-1), (V-ref['volume'])/max(ref['volume'],1e-9), (A-RA)/max(RA,1e-9), be, r['tess_s']))" "$f"; done
