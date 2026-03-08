/**
 * File:   fast_clipping.cc
 *
 * Date:   08.11.2024
 * Author: Jan Mikula
 * E-mail: jan.mikula@cvut.cz
 *
 */

#include "visis/core/clipping/fast_clipping.h"

using namespace visis;
using namespace visis::core;
using namespace visis::core::clipping;

Clipper2Lib::Paths64 clipping::FastIntersection(
    const Clipper2Lib::Paths64 &subj,
    const Clipper2Lib::Rect64 &subj_bb,
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
) {
    if (subj.empty() || clip.empty()) {
        return {};
    }
    if (!subj_bb.Intersects(clip_bb)) {
        return {};
    }
    auto clip_bb_subj = Clipper2Lib::RectClip(subj_bb, clip);
    if (clip_bb_subj.empty()) {
        return {};
    }
    auto clip_bb_subj_bb = Clipper2Lib::GetBounds(clip_bb_subj);
    auto subj_bb_clip = Clipper2Lib::RectClip(clip_bb_subj_bb, subj);
    if (subj_bb_clip.empty()) {
        return {};
    }
    return Clipper2Lib::Intersect(subj_bb_clip, clip_bb_subj, Clipper2Lib::FillRule::NonZero);
}

bool clipping::FastDifference(
    Clipper2Lib::Paths64 &subj,
    Clipper2Lib::Rect64 &subj_bb,
    const Clipper2Lib::Paths64 &clip,
    const Clipper2Lib::Rect64 &clip_bb
) {
    if (subj.empty() || clip.empty()) {
        return false;
    }
    if (!subj_bb.Intersects(clip_bb)) {
        return false;
    }
    auto clip_bb_subj = Clipper2Lib::RectClip(subj_bb, clip);
    if (clip_bb_subj.empty()) {
        return false;
    }
    auto clip_bb_subj_bb = Clipper2Lib::GetBounds(clip_bb_subj);
    auto subj_bb_clip = Clipper2Lib::RectClip(clip_bb_subj_bb, subj);
    if (subj_bb_clip.empty()) {
        return false;
    }
    subj = Clipper2Lib::Difference(subj, clip_bb_subj, Clipper2Lib::FillRule::NonZero);
    subj_bb = Clipper2Lib::GetBounds(subj);
    return true;
}
