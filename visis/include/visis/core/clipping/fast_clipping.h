/**
 * File:   fast_clipping.h
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#ifndef VISIS_CORE_CLIPPING_FAST_CLIPPING_H_
#define VISIS_CORE_CLIPPING_FAST_CLIPPING_H_

#include "trivis/utils/clipper_geom.h"

namespace visis::core::clipping {

Clipper2Lib::Paths64 FastIntersection(
    const Clipper2Lib::Paths64 &subj,
    const Clipper2Lib::Rect64 &subj_bb,
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
);

bool FastDifference(
    Clipper2Lib::Paths64 &subj,
    Clipper2Lib::Rect64 &subj_bb,
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
);

}

#endif //VISIS_CORE_CLIPPING_FAST_CLIPPING_H_
