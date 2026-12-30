import re,glob,csv,sys
R={}
for f in glob.glob('cg/*.txt'):
    a,d,n,ll=re.match(r'cg/(.+)\.(\w+)\.(\d+)\.(\d+)\.txt',f).groups(); t=open(f).read()
    g=lambda p:int(re.search(p,t).group(1).replace(',',''))
    R[a,d,int(n),int(ll)]=[g(r'I\s+refs:\s+([\d,]+)'),g(r'D\s+refs:\s+([\d,]+)'),g(r'D1\s+misses:\s+([\d,]+)'),g(r'LLd misses:\s+([\d,]+)'),g(r'Mispredicts:\s+([\d,]+)'),g(r'Branches:\s+([\d,]+)')]
w=csv.writer(sys.stdout); w.writerow('algo,dist,n,ll,instr,drefs,d1miss,llmiss,mispred,branches'.split(','))
for (a,d,n,ll),v in sorted(R.items(),key=lambda x:(x[0][1:],x[0][0])):
    if a!='NONE': b=R['NONE',d,n,ll]; w.writerow([a,d,n,ll]+[round((x-y)/n,3) for x,y in zip(v,b)])
