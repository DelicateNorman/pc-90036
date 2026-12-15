// Exact box exclusions for PC-90036. Use verify.py to supply the 48 slices.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <omp.h>
using namespace std;
using Z = int64_t;
constexpr Z Q=1<<23, H=1<<16, P=1<<17, K=Q/H;
constexpr int NS=48;
void require(bool ok) { if (!ok) throw runtime_error("uncertified"); }
inline Z sq(Z x){return x*x;}
inline Z mul(Z x,Z y){return (x*y)/Q;}
Z root(Z x) {
    require(x>=0 && x<=8*Q*Q);
    Z r=Z(sqrt(double(x)));
    require(sq(r)<=x && sq(r+1)>x);
    return r;
}
Z cosines[2*P], amp[H/2+1], midamp[H+1];
void tables(){
    // Taylor cosine on [0,pi/2]. Four quadrants by exact reflection.
    constexpr Z S=Z(1)<<30;
    for(Z j=0;j<=P/2;j++){
        Z t=(1686629713LL*j)/(P/2);
        Z t2=sq(t)/S, v=S;
        for(Z k=10;k>=1;k--){
            require(v>=0 && v<=S);
            v=S-((t2*v)/S)/(2*k*(2*k-1));
        }
        Z c=v/(S/Q);
        require(0<=c && c<=Q);
        cosines[j]=cosines[(2*P-j)%(2*P)]=c;
        cosines[P-j]=cosines[P+j]=-c;
    }
    for(Z j=0;j<=H;j++) midamp[j]=root((K*K/4)*j*(H-j));
    for(Z j=0;j<=H/2;j++) amp[j]=midamp[2*j];
}
inline Z cosine(Z j){return cosines[Z(uint64_t(j) & (2*P-1))];}
inline Z sine(Z j){return cosine(P/2-j);}
struct I {
    Z l=0,h=0;
    Z width()const{return h-l;}
    Z mid()const{return (l+h)/2;}
    bool meet(Z a,Z b){
        l=max(l,a);h=min(h,b);return l<=h;
    }
    Z radius()const{return (width()*355*K/2+112)/113;}
};
struct Box { I h[4],z[4],d[4],chi{0,P},ell{0,64}; };
I sinRange(Z left,Z right){
    if(right-left>=P)return {-Q,Q};
    Z u=sine(2*left),v=sine(2*right);
    I ans{min(u,v)-2,max(u,v)+2};
    if((P/4-left+4*P)%P<=right-left)ans.h=Q;
    if((3*P/4-left+4*P)%P<=right-left)ans.l=-Q;
    return ans;
}
Z asinup[H+1],asindown[H+1];
void inverseTable(){
    Z j=0,q=0;
    for(Z k=0;k<=H;k++){
        while(j<P/8 && sine(4*j)-2<=k*K)j++;
        asinup[k]=j;
        while(q<P/8 && sine(4*(q+1))+2<k*K)q++;
        asindown[k]=q;
    }
}
Z angleHi(Z u){
    if(u>=Q)return P/8;
    if(u>=0)return asinup[(u+K-1)/K];
    if(u < -Q)return -P/8;
    return -asindown[-u/K];
}

struct Slice {
    Z lo,hi,small,big,variance,tilt,neg,R[3];
    Z cap[H/2+1], mixed[65],shift[65];
    void init(){
        require(lo>0 && lo<=hi && hi<H && 0<small && small<=big && big<2*H/5);
        require(tilt>0 && tilt<Q/20 && neg>=0 && neg<Q);
        for(Z x:R) require(x>0 && x<Q);
        Z t=P/8;
        for(Z j=small;j<=big;j++){
            Z num=max(tilt*(H-3*j),neg*j);
            // Retain the first grid point known to be strictly past
            // the allowed sine, or the full endpoint pi/4.
            while(t>1 && (sine(4*(t-1))-2)*j>num)t--;
            cap[j]=t;
        }
    }
    bool reduce(Box& b)const{
        Z left=0,right=0;
        for(auto i:b.h){left+=i.l;right+=i.h;}
        if(right<lo || left>hi)return false;
        Z sum=0;
        for(int i=0;i<4;i++){
            I& e=b.h[i];
            if(!e.meet(max(b.h[0].l,lo-right+e.h),hi-left+e.l))return false;
            Z v=max({Z(0),4*e.l-hi,lo-4*e.h});sum+=v*v;
            if(!b.d[i].meet(-cap[e.l],cap[e.l]))return false;
        }
        if(sum>variance)return false;
        // h[0] is continuous, so the grid endpoint must round hi/4 up.
        if(!b.h[0].meet(0,min({(hi+3)/4,b.h[1].h,b.h[2].h,b.h[3].h})))return false;
        for(int i=1;i<4;i++)if(!b.z[i].meet(b.z[i-1].l,P-b.z[1].l))return false;
        for(int i=2;i>0;i--)if(!b.z[i].meet(0,b.z[i+1].h))return false;
        if(b.chi.width()<P || b.ell.h<64){
            Z minL=((tilt-1)*b.ell.l)/64,maxL=(tilt*b.ell.h+63)/64;
            Z err=4*mul(maxL,maxL)+4;
            for(int i=0;i<4;i++){
                I y=b.z[i],h=b.h[i];
                I r=sinRange(2*y.l+b.chi.l,2*y.h+b.chi.h);
                Z upper=H*Q/h.l+1-3*Q;
                Z lower=(Q-err)*H/h.h-3*Q;
                Z pl=mul(lower,lower<0?maxL:minL)-1;
                Z ph=mul(upper,upper<0?minL:maxL)+1;
                Z tl=min({r.l*pl,r.h*pl,r.l*ph,r.h*ph})/Q-1;
                Z th=max({r.l*pl,r.h*pl,r.l*ph,r.h*ph})/Q+1;
                if(tl>Q||th< -Q||!b.d[i].meet(-angleHi(-tl),angleHi(th)))return false;
            }
        }
        return true;
    }
};
struct Vec {
    Z x,y;
    Z dot(Vec w)const{return x*w.x+y*w.y;}
    Z der(Vec w)const{return x*w.y-y*w.x;}
};
// All floating calculations below propose integer witnesses only.
struct Test {
    const Box& box;
    const Slice& s;
    Z A[4][4],B[4][4],z[4],d[4],r[4][4],mx[4],gain[3],R[3];
    static Z proposal(double x){
        require(x>=-Q && x<=Q);
        return Z(x);
    }
    Test(const Box& b,const Slice& slice):box(b),s(slice){
        Vec t[4][4], w[4];
        double x[4]={},y[4]={};
        for(int i=0;i<4;i++){
            Z u=b.z[i].l+b.z[i].h,v=b.d[i].l+b.d[i].h;
            Z phase[]={4*u,2*(u+v),u-v,3*u+v};
            z[i]=b.z[i].radius();d[i]=b.d[i].radius();
            r[i][0]=4*z[i];r[i][1]=2*(z[i]+d[i]);
            r[i][2]=z[i]+d[i];r[i][3]=3*z[i]+d[i];
            Z h=b.h[i].l+b.h[i].h;
            for(int j=0;j<4;j++){
                t[i][j]={cosine(phase[j]),sine(phase[j])};
                double factor=j==0?(H-h)*(K/2):j==1?h*(K/2):midamp[h];
                x[j]+=factor*t[i][j].x;y[j]+=factor*t[i][j].y;
            }
        }
        Z shift=s.shift[b.ell.l],ang=-2*(b.chi.l+b.chi.h);
        Vec dir{cosine(ang),sine(ang)};
        x[0]+=double(shift)*dir.x; y[0]+=double(shift)*dir.y;
        R[0]=s.R[0];R[1]=s.R[1];R[2]=s.mixed[b.ell.h];
        for(int g=0;g<3;g++){
            double len2=0;
            for(int j=g;j<=(g==2?3:g);j++)len2+=x[j]*x[j]+y[j]*y[j];
            const double len=sqrt(len2);
            gain[g]=proposal(min(double(Q),max(0.,len/Q-R[g])));
            Z n=0;
            for(int j=g;j<=(g==2?3:g);j++){
                double scale=(Q-1)/max(1.,len);
                w[j]={proposal(x[j]*scale),proposal(y[j]*scale)};
                n+=w[j].dot(w[j]);mx[j]=root(w[j].dot(w[j]))+1;
            }
            require(n<=Q*Q);
        }
        Z proj=dir.dot(w[0])/Q-5-2*b.chi.radius();
        R[0]-=max(Z(0),mul(shift,Q+proj));
        require(R[0]>=-Q);
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            A[i][j]=t[i][j].dot(w[j])/Q;
            B[i][j]=t[i][j].der(w[j])/Q;
        }
    }
    // One harmonic group at a time. Taylor remainder plus the
    // unconditional bound by the length of the witness.
    bool simple(int g)const{
        Z total=-R[g]*Q;
        for(int i=0;i<4;i++){
            Z v=0;
            for(int j=g;j<=(g==2?3:g);j++){
                Z e=r[i][j], rem=mul(e,e)+1;
                Z u=A[i][j]-5-mul(e,abs(B[i][j])+5)-1-mul(rem,mx[j])/2-1;
                v+=max(-mx[j],u);
            }
            I h=box.h[i];
            Z scale=g==0?(H/2-(v>=0?h.h:h.l))*K:
                    g==1?(v>=0?h.l:h.h)*K:
                    v>=0?min(amp[h.l],amp[h.h]):amp[clamp(H/4,h.l,h.h)]+1;
            total+=v*scale;
        }
        return total>0;
    }
    bool mixed(Z u,Z v,Z w)const{
        require(min({u,v,w})>=0 && max({u,v,w})<=Q);
        const Z p[]={u,v,w,w};
        Z total=-(R[0]*u+R[1]*v+R[2]*w);
        for(int i=0;i<4;i++){
            Z value[4],der[4];
            for(int j=0;j<4;j++){
                Z rem=mul(r[i][j],r[i][j])+1;
                value[j]=mul(A[i][j],p[j])-6-mul(rem,p[j])/2-1;
                der[j]=mul(B[i][j],p[j]);
            }
            const I h=box.h[i];
            Z mid=(h.l+h.h)*(K/2), floorJ=midamp[h.l+h.h];
            require(floorJ>0);
            Z low=INT64_MAX;
            for(Z t:{h.l,h.h}){
                Z q=t*K, a=Q/2-q;
                Z tangent=((mid+q)*(Q/4)-mid*q)/floorJ+1;
                require(0<=tangent && tangent<=2*Q);
                Z base=a*value[0]+q*value[1];
                Z diff=4*mul(a,der[0])+2*mul(q,der[1]);
                Z diff2=2*mul(q,der[1]);
                for(Z j:{amp[t],tangent}){
                    Z g1=mul(j,der[2]),g3=mul(j,der[3]);
                    Z F=base+j*(value[2]+value[3])
                         -z[i]*(abs(diff+g1+3*g3)+160)
                         -d[i]*(abs(diff2-g1+g3)+160);
                    low=min(low,F);
                }
            }
            total+=low;
        }
        return total>0;
    }
};

struct Search {
    Z nodes=0,leaves=0;
    int maxdepth=0;
    void visit(Box b,int depth,const Slice& s){
        require(depth<240);
        maxdepth=max(depth,maxdepth);
        ++nodes;
        if(!s.reduce(b)){++leaves;return;}
        Test t(b,s);
        for(int g=0;g<3;g++)if(t.gain[g]>0 && t.simple(g)){++leaves;return;}
        if(t.mixed(t.gain[0],t.gain[1],t.gain[2]) ||
           (depth>38 && (t.mixed(0,0,Q) || t.mixed(15*Q/100,Q/4,Q) ||
                         t.mixed(3*Q/10,4*Q/5,Q)))){++leaves;return;}
        Z best=0;I* cut=nullptr;
        for(int i=0;i<4;i++){
            auto choose=[&](I& x,Z score){
                if(x.width()>1 && score>best){best=score;cut=&x;}
            };
            choose(b.z[i],314*b.z[i].width());
            choose(b.h[i],165*b.h[i].width());
            choose(b.d[i],104*b.d[i].width());
            choose(b.chi,10*b.chi.width());
            choose(b.ell,3800*b.ell.width());
        }
        require(cut!=nullptr);
        I old=*cut;
        cut->h=old.mid();
        visit(b,depth+1,s);
        *cut={old.mid(),old.h};
        visit(b,depth+1,s);
    }
    void run(const Slice& s){
        Box b;
        for(int i=0;i<4;i++){
            b.h[i]={s.small,s.big};
            b.z[i]={0,i?P:0};
            b.d[i]={-P/8,P/8};
        }
        visit(b,0,s);
        require(2*leaves==nodes+1);
    }
};
static Slice slices[NS];
int main(){
    tables();inverseTable();
    Search searches[NS];
    for(auto& s:slices){
        cin>>s.lo>>s.hi>>s.small>>s.big>>s.variance>>s.tilt>>s.neg;
        for(auto& x:s.R)cin>>x;
        for(auto& x:s.mixed)cin>>x;
        for(auto& x:s.shift)cin>>x;
        require(bool(cin));s.init();
    }
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<NS;i++){
        searches[i].run(slices[i]);
    }
    Z count=0;
    for(int i=0;i<NS;i++){
        auto& x=searches[i];
        cout<<"slice "<<i<<" nodes "<<x.nodes<<" leaves "<<x.leaves<<" depth "<<x.maxdepth<<"\n";
        count+=x.nodes;
    }
    cout<<"All "<<NS<<" closed slices excluded, "<<count<<" nodes in total.\n";
}
