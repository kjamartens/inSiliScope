// SPDX-License-Identifier: BSD-3-Clause
// What a spec says about its light: the inputs of the dyes' rates (the kinetic env), the laser lines at the sample,
// the excitation geometry, the beams and the CSLM pinhole.
// (Was in ScopeMovie.h; a header of its own since 2026-12-08, so the light history needs no movie header.
// Code: ScopeMovie.cpp.)
#pragma once

#include "scope/ScopeSpec.h"
#include "lightfield/BfpMaps.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace sim {

// The kinetic env of a spec (base/SpecValues.h KineticEnv).
KineticEnv ScopeKineticEnv(const ScopeSpec& spec);
// The excitation a spec's light path brings to the sample (every laser line
// through the excitation filter and the dichroic), kW/cm^2; 0 (or a bad
// spec): it lights nothing.
double ScopeSampleIntensityKwCm2(const ScopeSpec& spec);
// The light history's inputs (lightfield/LightRecords.h). The laser lines reaching the sample: each line's kW/cm^2 through the
// excitation filter x the dichroic's reflectance at it, lines at 0 left out; false (err) on a bad spec.
struct LaserLine;
bool ScopeSampleLines(const ScopeSpec& spec, std::vector<LaserLine>& lines, std::string& err);
// The labels a movie lit by a past env makes under the current spec (the env's light keys, and its dye keys while
// every structure's dye and mode are the current ones; a dye or mode changed since: the current dye under the past
// light): the rates that past ran at. env = ScopeKineticEnv(cur): the movie's own labels.
struct LabelPhysics;
bool ScopeEnvLabels(const ScopeSpec& cur, const KineticEnv& env, std::vector<LabelPhysics>& labels, std::string& err);

// The BFP position a spec asks for (JS scopeBfpPosition): illum-bfp, else the light preset's bfpPosition (DNA-PAINT:
// HILO) with the mounted specimen's in its place when it has one (the nanorulers: TIRF); 0 (epi) otherwise.
double ScopeBfpPosition(const ScopeSpec& spec);
// The BFP position a light preset sets: its bfpPosition (NaN: none, epi 0) with the mounted specimen's in its place when
// the preset has one (a host applying a preset by name: Lasers.Preset).
double ScopePresetBfpPosition(const ScopeSpec& spec, double presetBfp);
// The excitation geometry of a spec (JS scopeExcitation; Excitation.h): the beam profile over the FOV, the BFP
// position, the objective and the medium; the HILO sheet pivots at the focal plane (focus-um + z).
struct ExcitationSpec;
ExcitationSpec ScopeExcitationSpec(const ScopeSpec& spec);
// The images of img("name") in bfp-maps (lightfield/BfpMaps.h BfpImageStore; the default context's): a TIFF's bytes
// under a name (an empty buffer removes it); the image of a name (the store's, else the file's), nullptr and err when
// neither; the store itself, for the maps' rasters (BfpLight::RasterSum).
void ScopeRegisterBfpImage(const std::string& name, const uint8_t* data, size_t n);
std::shared_ptr<const BfpImage> ScopeFindBfpImage(const std::string& name, std::string& err);
BfpImageStore& ScopeBfpImages();
// The CSLM pinhole's radius in the sample for light of lambdaNm, um: half of cslm-pinhole-au x 1.22 lambda / NA; 0 without
// one (cslm-pinhole-au 0 or not CSLM; spec/ALGORITHM.md "CSLM pinhole").
double ScopePinholeRadiusUm(const ScopeSpec& spec, double lambdaNm);
// Its re-scan magnification M (cslm-rescan, 0.25..5): 1 without a pinhole. pixel-nm is the sample's pixel: a host that
// works it out from the optics divides by M (MM SceneState::PixelSizeNm, the viewer's setPixelSize).
double ScopeRescan(const ScopeSpec& spec);
// The beams of a spec (SimPattern.h; spec/ALGORITHM.md "Structured illumination"): sim-type's beams at illum-bfp,
// polarized per sim-polarization, with the program (sim-phases, sim-angles, sim-order, sim-angle0-deg, sim-phase0, the
// phase drift, the phase matrix sim-pair-phase.<s>.<k>) and the matrix's rows (beam.<j>.<column>) over them; empty beams =
// the legacy single beam.
struct BeamSet;
BeamSet ScopeBeamSet(const ScopeSpec& spec);
// The part of a beam set the kinetics' light depends on (the cycle mean: beams, polarization, angles), for a light
// history's chapter key; empty for the legacy beam.
std::string ScopeBeamMeanKey(const ExcitationSpec& e);
// "beam.<j>.<column>" keys (SimPattern.h BeamColumnNames): j, and the column; -1 for another name.
int BeamKeyIndex(const std::string& name, int* column);
// "sim-pair-phase.<s>.<k>" keys (the phase matrix, Lasers.PatternPhaseMatrix: the phase difference in degrees between
// opposing pair k's beams at state s = angle x phases + phase; SimPattern.h OpposingPairs): s, and k; -1 for another
// name.
int PhaseKeyIndex(const std::string& name, int* pair);
// A host's view of a spec's excitation (the adapter's illumination history and readouts): the geometry and the line
// shares of the first mounted label's main state (empty when no label emits); lightKinetics (optional): whether a
// mounted label's kinetics follow the light (any mode but DNA-PAINT, whose binding needs none). False (err) when the
// spec is bad.
class Excitation;
struct ExcitationLine;
bool ScopeExcitation(const ScopeSpec& spec, Excitation& out, std::vector<ExcitationLine>& shares, std::string& err,
                     bool* lightKinetics = nullptr);

} // namespace sim
