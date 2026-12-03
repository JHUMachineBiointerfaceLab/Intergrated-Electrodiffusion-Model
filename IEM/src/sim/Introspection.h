//
// Created by kopal on 7/3/2026.
//

#ifndef FIBERMODELING_INTROSPECTION_H
#define FIBERMODELING_INTROSPECTION_H

#include <string>
#include <unordered_map>
#include <vector>
#include <eigen3/Eigen/Core>

struct allVariables;
struct allParameters;

template <class Accessor>
Eigen::VectorXd thunk(const allVariables& vars, const void* p)
{
    const auto& acc = *static_cast< const Accessor* >(p);
    return acc(vars);
}

template <auto... Ms>
    struct MemberChain;

template <auto M>
struct MemberChain<M>
{
    template <class Obj>
    decltype(auto) operator()(Obj&& o) const noexcept {
        return std::forward<Obj>(o).*M;
    }
};

template <auto M, auto... Ms>
struct MemberChain<M, Ms...>
{
    template <class Obj>
    decltype(auto) operator()(Obj&& o) const noexcept {
        return MemberChain<Ms...>{}(std::forward<Obj>(o).*M);
    }
};

template <auto M>
struct PingPong {
    Eigen::VectorXd operator()(const allVariables& vars) const noexcept {
        return (vars.*M)[ 0 ];
    }
};

class Retriever
{
public:
    using getter = Eigen::VectorXd(*)(const allVariables& vars, const void* ctx);

    Retriever(const void* _accessor, getter _get)
        : accessor(_accessor), get(_get) {};

    template<class Accessor>
    Retriever(const Accessor *acc) : accessor(acc), get(&thunk<Accessor>) {};

    const void* accessor;
    getter get;

    template <class Accessor>
    static Retriever* Make(const Accessor* acc)
    {
        return new Retriever(acc, &thunk<Accessor>);
    }
};

class Introspection
{
public:
    using InnerMap = std::unordered_map<std::string, Retriever>;
    static InnerMap varmap;

    static Eigen::VectorXd get(std::string, allVariables& vars);
    static Eigen::VectorXd get(std::string, allVariables& vars, std::vector<int> cids);
};


#endif //FIBERMODELING_INTROSPECTION_H
