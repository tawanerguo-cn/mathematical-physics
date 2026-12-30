// Independent check of the finite single-cycle bounds using homogenized inequalities.
#define RING_LIBRARY
#include "rings.cpp"
#include "cones.hpp"

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    slots.resize(BIT);
    getdata();
    for(auto& lab:profiles){
        info.clear();info.resize(rings.size());
        for(int i=0;i<(int)rings.size();i++)init_ring(lab,i);
    }
    array<Z,8> graphs{},vertices{},possible{};
    int maxentry=0;
    for(auto& [key,from_orders]:cache){
        int k=key.at(0),M=k,w=k+1;
        const int dim=k+2;
        assert(2<=k && k<=7);
        graphs.at(k)++;
        // Use g_i=M-d_i>=0 and a slack in one actual F inequality.
        // No wall d_i>=0 is imposed: it could create artificial vertices at d_i=0.
        cones::Walls walls;
        int index=1,lim=0;
        Rvec maxval{};
        bool found=false;
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            int u=key.at(index++);
            if(u==100)continue;
            lim=max(lim,u);
            auto cap=axis(i)+axis(j);
            cap[w]=u;
            if(!found){maxval=cap-axis(M);found=true;}
            else walls.push_back(cap-maxval);
        }
        assert(found);
        set<Elev> results;
        for(const auto& ray:cones::dd(dim,walls)){
            const auto& r=ray.a;
            if(!r[w] || *min_element(r.begin(),r.begin()+k)!=0)continue;
            int value=dot(maxval,r);
            vertices.at(k)++;
            assert(r[w]==1 && 0<=value && value<=2*lim);
            maxentry=max(maxentry,value);
            Elev v{};
            for(int i=0;i<k;i++){v[i]=value-r[i];assert(v[i]>=0);}
            v[7]=value;
            results.insert(v);
        }
        set<Elev> expected(from_orders.begin(),from_orders.end());
        assert(expected.size()==from_orders.size() && expected==results);
        possible.at(k)+=expected.size();
    }
    for(int k=2;k<=7;k++)if(graphs[k]){
        cout<<"C "<<k<<" "<<graphs[k]<<" "<<vertices[k]<<" "<<possible[k]<<"\n";
    }
    cout<<"S "<<n<<" "<<cache.size()<<" "<<maxentry<<" "<<cones::highwater<<" "<<cones::totalrays<<"\n";
}
