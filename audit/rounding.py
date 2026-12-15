"""Check every trigonometric sample, inverse bracket and tilt cap against Arb.

Run with the path to a checked-out PC-90036 directory as the argument.
"""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Assertions are required.")

root = Path(sys.argv[1]).resolve()
spec = importlib.util.spec_from_file_location("bounds", root/"verify.py")
driver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(driver)
rows = [driver.slice_bounds(j) for j in range(driver.N)]
inputs = "".join(" ".join(map(str,row))+"\n" for row in rows)
wrapper = """
#define main unused_certificate_main
#include "verify.cpp"
#undef main
int main(){
    tables(); inverseTable();
    cout<<Q<<" "<<H<<" "<<P<<" "<<NS<<"\\n";
    for(int i=0;i<2*P;i++) cout<<cosine(i)<<" ";
    cout<<"\\n";
    for(int i=0;i<=H;i++) cout<<asindown[i]<<" "<<asinup[i]<<" ";
    cout<<"\\n";
    for(auto& s:slices) {
        cin>>s.lo>>s.hi>>s.small>>s.big>>s.variance>>s.tilt>>s.neg;
        for(auto& x:s.R)cin>>x;
        for(auto& x:s.mixed)cin>>x;
        for(auto& x:s.shift)cin>>x;
        require(bool(cin));s.init();
        for(int i=s.small;i<=s.big;i++) cout<<s.cap[i]<<" ";
        cout<<"\\n";
    }
}
"""
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/"tables"
    subprocess.run(["g++","-O2","-std=c++17","-x","c++","-I",str(root),"-","-o",str(exe)],
                   text=True,input=wrapper,check=True)
    out=subprocess.check_output([exe],text=True,input=inputs).splitlines()

Q,H,P,N=map(int,out[0].split())
assert Q==driver.Q and H==driver.H and N==driver.N
ctx.prec=128
angle=arb.pi()/P
samples=list(map(int,out[1].split()))
assert len(samples)==2*P
for j,x in enumerate(samples):
    assert abs((angle*j).cos()*Q-x)<2
print("Arb confirms error < 2 units for",len(samples),"cosine entries.")
lut=[(4*i*angle).sin() for i in range(P//8+1)]
inverse=list(map(int,out[2].split()))
assert len(inverse)==2*(H+1)
for j in range(H+1):
    low,high=inverse[2*j:2*j+2]
    assert 0<=low<=high<=P//8
    assert low==0 or lut[low]*H<j
    assert high==P//8 or lut[high]*H>j
print("Outward inverse brackets:",H+1)
total=0
old_fail=[]
for j,row in enumerate(rows):
    lo,hi,small,big,variance,tilt,neg=row[:7]
    exact=(2*driver.S+driver.T*(j+1)/N)*H/4
    assert exact<=(hi+3)//4
    if exact>hi//4:
        old_fail.append(j)
    caps=list(map(int,out[3+j].split()))
    assert len(caps)==big-small+1
    for i,c in enumerate(caps,small):
        assert 0<=c<=P//8
        assert c==P//8 or lut[c]*(Q*i)>max(tilt*(H-3*i),neg*i)
        total+=1
print("Row-cap upper endpoints strictly outward or at maximum:",total)
print("Slices whose continuous quarter-bound exceeded the old integer floor:",len(old_fail))
