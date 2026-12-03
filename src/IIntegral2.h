#pragma once

#include "Common.h"
#include "Integral.h"

// Region-I entry point for the shared direct-interval evaluator.
template<typename Real, typename Complex>
class IIntegral2 : public Integral<Real, Complex> {
public:
    explicit IIntegral2(ForwardRayTracing<Real, Complex> &data_) : Integral<Real, Complex>(data_,
                                                                                           TypeName<IIntegral2<Real, Complex>>::Get()) {
    }

    void calc(bool is_plus) {
        this->data.I_integral_q->calc_four_real(is_plus);
    }
};

template<typename Real, typename Complex>
struct TypeName<IIntegral2<Real, Complex>> {
    static std::string Get() {
        return fmt::format("IIntegral2<{}, {}>", TypeName<Real>::Get(), TypeName<Complex>::Get());
    }
};
