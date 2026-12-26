# cut boxes (k = i + j): the bound of B2k H against direct values of H at points of the part c <= a + b of the box
import subprocess, random, re, sys
tab=sys.argv[1]; m=int(sys.argv[2]); n=int(sys.argv[3]); M=20*m; random.seed(5); bad=0; done=0; worst=9
while done<n:
    i=random.randint(M//10,M//2); j=random.randint(i,int(M*0.6)); k=i+j
    o=subprocess.run(['./B2k','H',tab,str(m),str(i),str(j),str(k),'200'],capture_output=True,text=True).stdout
    mt=re.search(r'H >= ([0-9.e+-]+)',o)
    if not mt: continue
    Hb=float(mt.group(1))
    if Hb<=0: continue
    done+=1
    for (x,y,z) in [(0.98,0.98,0.99),(0.03,0.03,0.05),(random.random(),random.random(),None)]:
        if z is None: z=random.random()*min(1.0,x+y)
        a,b,c=(i+x)/M,(j+y)/M,(k+z)/M
        o2=subprocess.run(['python3','../w/direct.py',tab,'H','%.6f'%a,'%.6f'%b,'%.6f'%c],capture_output=True,text=True).stdout
        Hd=float(re.search(r'= ([0-9.e+-]+)',o2).group(1)); r=(Hd-Hb)/Hd; worst=min(worst,r)
        if Hd<Hb: bad+=1
        print('box (%d,%d,%d)/%d  point (%.6f,%.6f,%.6f)  bound %.9g  direct %.9g  (direct - bound)/direct %.5f %s'%(i,j,k,M,a,b,c,Hb,Hd,r,'BELOW THE BOUND' if Hd<Hb else ''),flush=True)
print('boxes %d, points %d, direct value below the bound: %d, smallest (direct - bound)/direct: %.5f'%(done,3*done,bad,worst))
