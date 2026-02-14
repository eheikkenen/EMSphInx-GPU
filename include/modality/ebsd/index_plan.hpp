#pragma once

#include "portability/device.hpp"

namespace emsphinx {
    template <typename Real>
    class Indexer;

    namespace ebsd {

struct IndexPlanCommon {
  int bw;
  int width, height;
};

template<class Real>
struct DevicePlan {
  IndexPlanCommon common;
  ex_view1d<Real>  qu_np;
  ex_view2d<Real>  pattern_batch;
};

template<class Real>
DevicePlan<Real> make_device_plan(const emsphinx::Indexer<Real>& idx);

}}