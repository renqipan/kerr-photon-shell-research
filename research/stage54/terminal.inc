    // On t>=1/2 the terminal longitude is convex and increasing.
    // The aperture is concave and decreasing on its visible part.
    Angle terminal(I t) const {
        assert(S/4<=t && t<=3*S/4);
        const I u=absolute(t-S/2)*(2*M);
        const I i=u/S, f=u%S;
        assert(0<=i && i<=M/2);
        Angle out=table[M/2+i];
        if(f>0) {
            assert(i<M/2);
            const auto &next=table[M/2+i+1];
            const auto &prev=table[M/2+max<I>(0,i-1)];
            // C++ truncates toward zero. Leave one integer for roundoff.
            const auto delta=[&](I b,I a) {return I((W(b-a)*f)/S);};
            if(i>0)
                out[0]=max(out[0],out[0]+delta(out[0],prev[1])-1);
            out[1]=min(next[1],out[1]+delta(next[1],out[1])+1);
            if(out[3]>=0 && i>0)
                out[3]=min(out[3],out[3]+delta(out[3],prev[2])+1);
            if(next[2]>0)
                out[2]=max(next[2],out[2]+delta(next[2],out[2])-1);
            else
                out[2]=0;
        }
        assert(out[0]<=out[1] && out[2]>=0 && (out[3]<0 || out[2]<=out[3]));
        if(t<S/2) {
            std::swap(out[0],out[1]);
            out[0]=-out[0];
            out[1]=-out[1];
        }
        return out;
    }
