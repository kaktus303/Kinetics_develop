import os,subprocess,re,time,sys
for exe in sys.argv[1:]:
 for n in (1,2,4,8,16):
    t=time.perf_counter()
    p=subprocess.run(['./'+exe],env=dict(os.environ,OMP_NUM_THREADS=str(n),OMP_DYNAMIC='FALSE'),stdout=subprocess.PIPE,check=True)
    s=time.perf_counter()-t
    count=int(re.search(rb'ierations = (\d+)',p.stdout)[1])
    print(exe,n,round(s,3),count,round(count/s/1e6,3),flush=True)
