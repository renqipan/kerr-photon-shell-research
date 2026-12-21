// Deterministic fixed-point enclosure of one Chebyshev patch.
// Build with -ftrapv and assertions enabled. No floating-point operations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>

#ifdef NDEBUG
#error "The enclosure requires assertions"
#endif

using std::max;
using std::min;
using I = std::int64_t;
using W = __int128_t;
#ifdef HIGH
constexpr int N=18, SHIFT=35;
#else
constexpr int N=13, SHIFT=40;
#endif
constexpr int M=384;
constexpr I S=I(1)<<SHIFT, Q=I(1)<<24;
constexpr I EVAL=N*N+N;
constexpr I LIMIT=I(1)<<55;
using Row=std::array<I,N>;
using Poly=std::array<Row,N>;
using Angle=std::array<I,4>;

I absolute(I x) { return x<0 ? -x : x; }
I ceil_shift(I x, int k) {
    assert(x>=0 && k>=0 && k<=45);
    return (x+((I(1)<<k)-1))>>k;
}
I scale(I t, I x) { return I((W(t)*x)/S); }

// At each step the discarded remainder is less than one in units of 1/S.
// Its contribution to the final value is multiplied by a T polynomial.
I clenshaw(const Row& c, I x) {
    I a=0,b=0;
    int top=N-1;
    while(top>0 && !c[top]) --top;
    if(top==0) return c[0];
    for (int k=top; k>0; --k) {
        const I next=scale(a,2*x)-b+c[k];
        b=a;
        a=next;
    }
    return scale(a,x)-b+c[0];
}
I eval(const Poly& P, I z, I v) {
    Row partial;
    for(int i=0; i<N; ++i) partial[i]=clenshaw(P[i],v);
    return clenshaw(partial,z);
}

// With period L and radius R, translate the active intervals to [0,2R].
// These primitives have derivatives 1_E and 2*primitive1, respectively.
W integral(I x, I R, I L, bool twice) {
    x+=R;
    I r=x/L,v=x%L;
    if(v<0) --r,v+=L;
    if(!twice) return W(2)*r*R+min(v,2*R);
    I b=max<I>(0,v-2*R);
    return W(2)*R*r*(r*L+L-2*R+2*v)+W(v)*v-W(b)*b;
}

I fraction(I d, I R, I a, I b, I L, bool upper) {
    if(R<0) return 0;
    if(2*R>=L) return Q;
    if(a>b) std::swap(a,b);
    assert(0<=d && d<=L/2 && 0<=a && b<(I(1)<<48));
    if(b==0) return d<=R ? Q : 0;
    W num,den;
    if(!a) {
        num=integral(d+b,R,L,false)-integral(d-b,R,L,false);
        den=2*b;
    } else {
        num=integral(d+a+b,R,L,true)-integral(d+a-b,R,L,true)
           -integral(d-a+b,R,L,true)+integral(d-a-b,R,L,true);
        den=W(8)*a*b;
    }
    assert(0<=num && num<=den);
    return I((num*Q+(upper ? den-1 : 0))/den);
}

struct Patch {
    Poly P[3]={}, grad[2][2]={};
    I err[3]={}, slope[3][2]={}, H[2][3]={};
    Angle table[M+1];
    I pi_lo,pi_hi;
    int max_depth;
    W lower=0,upper=0;
    I leaves=0,partial=0,wide=0,visits=0;

    void read() {
        std::cin >> max_depth >> pi_lo >> pi_hi;
        assert(max_depth>=0 && max_depth<=22 && pi_lo>=3*S && pi_hi<4*S);
        assert(pi_hi-pi_lo==1);
        for(I& e:err) {
            std::cin >> e;
            assert(e>=0 && e<S);
        }
        for(int m=0;m<3;m++) {
            I norm=0;
            for(I i=0;i<N;i++) for(I j=0;j<N;j++) {
                I c;
                std::cin >> c;
                I u=absolute(c);
                P[m][i][j]=c;
                norm+=u;
                assert(norm<LIMIT);
                slope[m][0]+=u*i*i;
                slope[m][1]+=u*j*j;
                if(m<2) {
                    H[m][0]+=u*(i*i*(i*i-1)/3);
                    H[m][1]+=u*(i*i*j*j);
                    H[m][2]+=u*(j*j*(j*j-1)/3);
                    for(I k=i-1;k>=0;k-=2) grad[m][0][k][j]+=c*i*(k==0?1:2);
                    for(I k=j-1;k>=0;k-=2) grad[m][1][i][k]+=c*j*(k==0?1:2);
                }
            }
            assert(slope[m][0]<LIMIT && slope[m][1]<LIMIT);
        }
        for(auto &hess:H) for(I h:hess) assert(h>=0 && h<LIMIT);
        for(auto& row:table) {
            for(I& a:row) { std::cin>>a; assert(absolute(a)<4*S); }
            assert(row[0]<=row[1] && row[2]>=0 && (row[3]<0 || row[3]>=row[2]));
        }
        assert(std::cin.good());
    }

    I radius(int m, int i, int j) const {
        return err[m]+EVAL+ceil_shift(slope[m][0],i)+ceil_shift(slope[m][1],j);
    }

    W skylo=0, skyhi=0;
    static constexpr int SKY_DEPTH=12;
    void sky(I z,I v,int i,int j) {
        I d=absolute(eval(P[0],z,v)-S/2), r=radius(0,i,j);
        if(d-r>S/2) return;
        int dep=i+j;
        const bool certain=d+r<=S/2;
        if(dep<SKY_DEPTH && (!certain || dep<9)) {
            const bool vert=(W(slope[0][1]+slope[2][1])<<i)>
                            (W(slope[0][0]+slope[2][0])<<j);
            I a=vert ? 0 : S>>(i+1);
            I b=vert ? S>>(j+1) : 0;
            sky(z-a,v-b,i+(!vert),j+vert);
            sky(z+a,v+b,i+(!vert),j+vert);
            return;
        }
        I low=Q,high=Q;
        if(!certain) {
            I a=absolute(eval(grad[0][0],z,v))>>i;
            I b=absolute(eval(grad[0][1],z,v))>>j;
            I error=err[0]+EVAL+ceil_shift(H[0][0],2*i+1)+ceil_shift(H[0][1],i+j)
                    +ceil_shift(H[0][2],2*j+1)+ceil_shift(EVAL,i)+ceil_shift(EVAL,j)+2;
            // Artificial period 32 must not lead to any second preimage.
            if(d+a+b+error+S/2<16*S) {
                low=fraction(d,S/2-error,a,b,32*S,false);
                high=fraction(d,S/2+error,a,b,32*S,true);
            } else low=0;
        }
        const I rho=eval(P[2],z,v), dr=radius(2,i,j);
        assert(0<=low && low<=high && high<=Q && rho+dr>=0 && rho+dr<512*S);
        const W size=W(1)<<(SKY_DEPTH-dep);
        skylo+=size*max<I>(0,rho-dr)*low;
        skyhi+=size*(rho+dr)*high;
    }

    void visit(I z,I v,int i,int j) {
        ++visits;
        ++leaves;
        const int depth=i+j;
        const I t=eval(P[0],z,v), dt=radius(0,i,j);
        I lo=t-dt, hi=t+dt;
        if(hi<S/4 || lo>3*S/4) return;
        const bool complete=lo>=S/4 && hi<=3*S/4;
        lo=max(lo,S/4);
        hi=min(hi,3*S/4);
        const I left=(lo-S/4)*(2*M)/S;
        const I right=((hi-S/4)*(2*M)+S-1)/S;
        assert(left>=0 && left<=right && right<=M);
        const auto& L=table[left];
        const auto& R=table[right];
        const I bmin=min(L[2],R[2]);
        // When a cell straddles t=1/2 use the equatorial entry.
        const I bmax=left<=M/2 && M/2<=right ? table[M/2][3] : max(L[3],R[3]);
        if(bmax<0) return;
        assert(L[0]<=R[1] && bmin<=bmax);
        const I center=(L[0]+R[1])/2;
        const I ang=max(center-L[0],R[1]-center);
        const I phi=absolute(eval(P[1],z,v)+center);
        const I period=2*pi_lo;
        const I rem=phi%period;
        const I dist=min(rem,period-rem);
        const I reduction=(phi/period+1)*2*(pi_hi-pi_lo);
        const I delta=radius(1,i,j)+ang+reduction;
        if(dist-delta>bmax) return;
        I low=Q, high=Q;
        if(!complete || dist+delta>=bmin) {
            if(depth<max_depth) {
                --leaves;
                const bool vertical=(W(slope[1][1]+5*slope[0][1])<<i)>
                                    (W(slope[1][0]+5*slope[0][0])<<j);
                I a=vertical ? 0 : S>>(i+1);
                I b=vertical ? S>>(j+1) : 0;
                visit(z-a,v-b,i+(!vertical),j+vertical);
                visit(z+a,v+b,i+(!vertical),j+vertical);
                return;
            }
            ++partial;
            const I a=absolute(eval(grad[1][0],z,v))>>i;
            const I b=absolute(eval(grad[1][1],z,v))>>j;
            const I taylor=ceil_shift(H[1][0],2*i+1)+ceil_shift(H[1][1],i+j)
                           +ceil_shift(H[1][2],2*j+1);
            const I error=err[1]+EVAL+ang+reduction+taylor
                         +ceil_shift(EVAL,i)+ceil_shift(EVAL,j)+2;
            const I extra=((a+b)/period+2)*2*(pi_hi-pi_lo);
            low=0;
            if(complete && bmin>error+extra)
                low=fraction(dist,bmin-error-extra,a,b,period,false);
            high=fraction(dist,bmax+error+extra,a,b,period,true);
            if(a+b+error+bmax>=pi_lo) ++wide;
        }
        assert(0<=low && low<=high && high<=Q);
        const I rho=eval(P[2],z,v), dr=radius(2,i,j);
        assert(rho+dr>=0 && rho+dr<512*S);
        const W size=W(1)<<(max_depth-depth);
        lower+=size*max<I>(0,rho-dr)*low;
        upper+=size*(rho+dr)*high;
    }
};

std::string decimal(W v) {
    assert(v>=0);
    if(v<10) return std::to_string(int(v));
    return decimal(v/10)+char('0'+int(v%10));
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int count;
    std::cin >> count;
    assert(count>0);
    for(int j=0;j<count;j++) {
        Patch p;
        p.read();
        p.visit(0,0,0,0);
        p.sky(0,0,0,0);
        assert(p.visits==2*p.leaves-1 && p.lower<=p.upper);
        std::cout<<decimal(p.lower)<<" "<<decimal(p.upper)<<" "<<p.leaves
                 <<" "<<p.partial<<" "<<p.wide<<" "<<decimal(p.skylo)<<" "<<decimal(p.skyhi)<<"\n";
    }
    return 0;
}
