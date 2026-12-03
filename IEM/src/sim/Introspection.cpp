//
// Created by kopal on 7/3/2026.
//

#include "Introspection.h"

#include "definitions.h"

Eigen::VectorXd Introspection::get(std::string name, allVariables& vars)
{
    if (!Introspection::varmap.contains(name)) throw std::out_of_range(name);
    auto ret = Introspection::varmap.at(name);
    return ret.get(vars, ret.accessor);
}

Eigen::VectorXd Introspection::get(std::string name, allVariables& vars, std::vector<int> cids)
{
    auto all = Introspection::get(name, vars);
    Eigen::VectorXd comp_data;
    comp_data.setConstant(cids.size(), 0.0);

    for (int i = 0; i < cids.size(); i++) {
        comp_data[i] = all[cids[i]];
    }

    return comp_data;
}

Introspection::InnerMap Introspection::varmap {
    { "V", Retriever(new PingPong<&allVariables::V>()) },
    { "Ve", Retriever(new PingPong<&allVariables::Ve>()) },
    { "Vp", Retriever(new PingPong<&allVariables::Vp>()) },
    { "Vi", Retriever(new PingPong<&allVariables::Vi>()) },

    { "IiNa", Retriever(new PingPong<&allVariables::IiNa_>()) },
    { "ImNa", Retriever(new PingPong<&allVariables::ImNa_>()) },
    { "IpNa", Retriever(new PingPong<&allVariables::IpNa_>()) },
    { "IbNa", Retriever(new PingPong<&allVariables::IbNa_>()) },
    { "IsNa", Retriever(new PingPong<&allVariables::IsNa_>) },
    { "IiK", Retriever(new PingPong<&allVariables::IiK_>()) },
    { "ImK", Retriever(new PingPong<&allVariables::ImK_>()) },
    { "IpK", Retriever(new PingPong<&allVariables::IpK_>()) },
    { "IbK", Retriever(new PingPong<&allVariables::IbK_>()) },
    { "IsK", Retriever(new PingPong<&allVariables::IsK_>()) },

    { "Nai", Retriever(new MemberChain<&allVariables::Nai>()) },
    { "Nap", Retriever(new MemberChain<&allVariables::Nap>()) },
    { "Nas", Retriever(new MemberChain<&allVariables::Nas>()) },
    { "Ki", Retriever(new MemberChain<&allVariables::Ki>()) },
    { "Kp", Retriever(new MemberChain<&allVariables::Kp>()) },
    { "Ks", Retriever(new MemberChain<&allVariables::Ks>()) },

    { "EiNa", Retriever(new PingPong<&allVariables::EiNa>()) },
    { "EmNa", Retriever(new PingPong<&allVariables::EmNa>()) },
    { "EpNa", Retriever(new PingPong<&allVariables::EpNa>()) },
    { "EbNa", Retriever(new PingPong<&allVariables::EbNa>()) },
    { "EsNa", Retriever(new PingPong<&allVariables::EsNa>()) },
    { "EiK", Retriever(new PingPong<&allVariables::EiK>()) },
    { "EmK", Retriever(new PingPong<&allVariables::EmK>()) },
    { "EpK", Retriever(new PingPong<&allVariables::EpK>()) },
    { "EbK", Retriever(new PingPong<&allVariables::EbK>()) },
    { "EsK", Retriever(new PingPong<&allVariables::EsK>()) },

    { "leak.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::leak, &LeakVars::leak, &LeakParams::IK>()) },
    { "leak.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::leak, &LeakVars::leak, &LeakParams::INa>()) },

    { "fastNa.m", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::fastNa, &BELLINGER::FastNaParams::m>()) },
    { "fastNa.h", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::fastNa, &BELLINGER::FastNaParams::h>()) },
    { "fastNa.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::fastNa, &BELLINGER::FastNaParams::INa>()) },

    { "persistentNa.p", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::persistentNa, &BELLINGER::PersistentNaParams::p>()) },
    { "persistentNa.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::persistentNa, &BELLINGER::PersistentNaParams::INa>()) },

    { "slowK.s", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::slowK, &BELLINGER::SlowKParams::s>()) },
    { "slowK.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::slowK, &BELLINGER::SlowKParams::IK>()) },

    { "fastK.n", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::fastK, &BELLINGER::FastKParams::n>()) },
    { "fastK.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::fastK, &BELLINGER::FastKParams::IK>()) },

    { "bell.pump.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::pump, &BELLINGER::NaKPumpParams::IK>()) },
    { "bell.pump.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::bell, &BELLINGER::AllVars::pump, &BELLINGER::NaKPumpParams::INa>()) },

    { "nav1x7.m", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x7, &TIGER::Nav1x7Params::m>()) },
    { "nav1x7.h", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x7, &TIGER::Nav1x7Params::h>()) },
    { "nav1x7.s", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x7, &TIGER::Nav1x7Params::s>()) },
    { "nav1x7.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x7, &TIGER::Nav1x7Params::INa>()) },

    { "nav1x8.m", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x8, &TIGER::Nav1x8Params::m>()) },
    { "nav1x8.h", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x8, &TIGER::Nav1x8Params::h>()) },
    { "nav1x8.s", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x8, &TIGER::Nav1x8Params::s>()) },
    { "nav1x8.u", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x8, &TIGER::Nav1x8Params::u>()) },
    { "nav1x8.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x8, &TIGER::Nav1x8Params::INa>()) },

    { "nav1x9.m", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x9, &TIGER::Nav1x9Params::m>()) },
    { "nav1x9.h", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x9, &TIGER::Nav1x9Params::h>()) },
    { "nav1x9.s", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x9, &TIGER::Nav1x9Params::s>()) },
    { "nav1x9.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::nav1x9, &TIGER::Nav1x9Params::INa>()) },

    { "kdr.n", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::kdr, &TIGER::KdrParams::n>()) },
    { "kdr.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::kdr, &TIGER::KdrParams::IK>()) },

    { "km.ns", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::km, &TIGER::KMParams::ns>()) },
    { "km.nf", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::km, &TIGER::KMParams::nf>()) },
    { "km.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::km, &TIGER::KMParams::IK>()) },

    { "ka.n", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::ka, &TIGER::KAParams::n>()) },
    { "ka.h", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::ka, &TIGER::KAParams::h>()) },
    { "ka.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::ka, &TIGER::KAParams::IK>()) },

    { "kna.w", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::kna, &TIGER::KNaParams::w>()) },
    { "kna.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::kna, &TIGER::KNaParams::IK>()) },

    { "hcn.ns", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::hcn, &TIGER::HCNParams::ns>()) },
    { "hcn.nf", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::hcn, &TIGER::HCNParams::nf>()) },
    { "hcn.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::hcn, &TIGER::HCNParams::IK>()) },
    { "hcn.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::hcn, &TIGER::HCNParams::INa>()) },

    { "tiger.pump.IK", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::pump, &TIGER::NaKPumpParams::IK>()) },
    { "tiger.pump.INa", Retriever(new MemberChain<&allVariables::ionChannels, &IonChannels::tiger, &TIGER::AllVars::pump, &TIGER::NaKPumpParams::INa>()) },
};
