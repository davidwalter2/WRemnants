#pragma once
#include <algorithm>
#include <cmath>
namespace wcomp {
using ROOT::VecOps::RVec;
struct Pair {
    RVec<float> pt,eta,iso,dz,dxy,dr,mass,dzsig;
    RVec<int> os,veto,low,origin,flav,mother,flags,sibling;
    int mask=0;
};
// Codes: 0 unmatched, 1 bottom, 2 charm, 3 photon, 4 onium,
// 5 pion/kaon, 6 other secondary, 7 prompt tau, 8 other prompt, 9 Z.
template<class Index, class Flav, class Id, class Mother, class Flags, class Status>
void identify(Pair& r, int i, int t, const Index& idx, const Flav& flav,
              const Id& id, const Mother& mom, const Flags& flags, const Status& status) {
    const int g=idx[i], n=id.size();
    bool valid=g>=0 && g<n && std::abs(id[g])==13;
    bool b=flav[i]==5, c=flav[i]==4, onium=false, light=false;
    int parent=0, mi=-1, sib=0;
    if (valid) {
        int j=g;
        for (int k=0;k<60;++k) {
            j=mom[j];
            if (j<0 || j>=n) break;
            const int p=std::abs(int(id[j]));
            if (p==13) continue;
            if (!parent) {parent=p; mi=j;}
            // Count heavy hadrons only, not shower quarks or incoming protons.
            const int q1=(p/1000)%10,q2=(p/100)%10,q3=(p/10)%10;
            if (p>=100 && p<1000000) {
                if (!q1 && (q2==4 || q2==5) && q2==q3) onium=true;
                else if (q1==5 || q2==5) b=true;
                else if (q1==4 || q2==4) c=true;
            }
            if (p==211 || p==321 || p==130 || p==310) light=true;
            if (p==22 || p==23 || p==24 || p<10 || p==21) break;
        }
        // Extra prompt opposite sign muon distinct from the W tag.
        if (flav[i]==1 || parent==22 || parent==23) {
            for (int j=0;j<n;++j) {
                if (j==idx[t] || id[j]!=-id[g] || status[j]!=1) continue;
                int m=mom[j];
                for (int k=0;k<20 && m>=0 && m<n && std::abs(id[m])==13;++k) m=mom[m];
                if (m==mi && mi>=0) { sib=2; break; }
                if (int(flags[j])&1) sib=1;
            }
        }
    }
    int code=!valid ? 0 : parent==22 ? 3 : parent==23 ? 9 :
             onium ? 4 : b ? 1 : c ? 2 : light ? 5 : flav[i]==15 ? 7 :
             flav[i]==1 ? 8 : 6;
    r.origin.push_back(code);
    r.flav.push_back(int(flav[i]));
    r.mother.push_back(parent);
    r.flags.push_back(valid ? int(flags[g]) : -1);
    r.sibling.push_back(sib);
}
template<class Veto, class Charge, class Loose, class Index, class Flav, class Id, class Mother, class Flags, class Status>
Pair pairs(int t,double pt0,double eta0,double phi0,int q0,
           const Veto& veto,const wrem::Vec_f& pt,const wrem::Vec_f& eta,const wrem::Vec_f& phi,
           const wrem::Vec_f& mass,const Charge& charge,const Loose& loose,
           const wrem::Vec_f& dz,const wrem::Vec_f& dzerr,const wrem::Vec_f& dxy,
           const wrem::Vec_f& iso,const Index& idx,const Flav& flav,const Id& id,
           const Mother& mom,const Flags& flags,const Status& status) {
    Pair r;
    ROOT::Math::PtEtaPhiMVector tag(pt0,eta0,phi0,wrem::muon_mass);
    for (int i=0;i<int(pt.size());++i) {
        if (i==t || !(veto[i] || (loose[i] && pt[i]>3. && std::abs(eta[i])<2.4))) continue;
        const double dr2=wrem::deltaR2(eta0,phi0,eta[i],phi[i]);
        const double m=(tag+ROOT::Math::PtEtaPhiMVector(pt[i],eta[i],phi[i],mass[i])).M();
        const double diff=double(dz[i])-dz[t];
        const bool os=charge[i]*q0<0;
        const bool low=loose[i] && os && pt[i]>3. && std::abs(eta[i])<2.4 &&
            std::abs(diff)<.2 && dr2<1. && m>=0. && m<12.;
        r.mask|=int(bool(veto[i]))+2*int(low);
        r.os.push_back(os); r.veto.push_back(veto[i]); r.low.push_back(low);
        r.pt.push_back(pt[i]); r.eta.push_back(eta[i]); r.iso.push_back(iso[i]);
        r.dz.push_back(diff); r.dxy.push_back(dxy[i]);
        r.dzsig.push_back(std::abs(diff)/std::max(1.e-6,std::hypot(double(dzerr[i]),double(dzerr[t]))));
        r.mass.push_back(m); r.dr.push_back(std::sqrt(dr2));
        identify(r,i,t,idx,flav,id,mom,flags,status);
    }
    return r;
}
}
