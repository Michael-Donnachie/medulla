/**
 * @file cuts.h
 * @brief Header file for definitions of analysis cuts.
 * @details This file contains definitions of analysis cuts which can be used
 * to select interactions. Each cut is implemented as a function which takes an
 * interaction object as an argument and returns a boolean. These are the
 * building blocks for defining more complex selections.
 * @author mueller@fnal.gov
*/
#ifndef CUTS_H
#define CUTS_H
#include <vector>
#include <numeric>
#include <cmath>
#include <algorithm>

#include "utilities.h"
#include "framework.h"
#include "selectors.h"
#include "include/bivariables.h"
#include "include/biselectors.h"

/**
 * @namespace cuts
 * @brief Namespace for organizing generic cuts which act on interactions.
 * @details This namespace is intended to be used for organizing cuts which act
 * on interactions. Each cut is implemented as a function which takes an
 * interaction object as an argument and returns a boolean. The function should
 * be templated on the type of interaction object if the cut is intended to be
 * used on both true and reconstructed interactions.
 */
namespace cuts
{   
    /**
     * @brief Apply a cut on the validity of the flash match.
     * @details A "valid" flash match is defined as a flash-interaction
     * association with a flash time that is not NaN and a flash match
     * status of 1. The upstream flash matching algorithm (OpT0Finder) has a
     * flash filter that restricts candidate flashes to near the beam window,
     * which means that the majority of cosmogenic interactions are not
     * flash matched. If no flash match is found, the flash time is NaN. This
     * cut is intended to be applied as a preselection cut to reduce comparisons
     * to NaN values, which tend to be noisy on stderr.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction on which to place the flash validity cut.
     * @return true if the interaction is flash matched and the time is valid.
     */
    template<class T>
    bool valid_flashmatch(const T & obj)
    {
        return obj.flash_times.size() > 0 && obj.is_flash_matched == 1 && !std::isnan(obj.flash_times[0]);
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, valid_flashmatch, valid_flashmatch);

    /**
     * @brief Apply no cut; all interactions passed.
     * @details This is a placeholder function for a cut which does not apply
     * any selection criteria. It is intended to be used in cases where a cut
     * function is required, but no selection is desired.
     * @tparam T the type of object (true or reco).
     * @param obj the interaction to select on.
     * @return true (always).
     */
    template<class T>
    bool no_cut(const T & obj) { return true; }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_cut, no_cut);

    /**
     * @brief Apply a cut to select neutrinos.
     * @details This function applies a cut to select neutrinos. This cut
     * makes use of the is_neutrino flag in the true interaction object and is
     * intended to be used to identify signal neutrinos.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction is a neutrino.
     * @note This cut is intended to be used for identifying neutrinos in
     * truth, which is useful for making signal definitions.
     */
    template<class T>
    bool neutrino(const T & obj) { return obj.nu_id >= 0; }
    REGISTER_CUT_SCOPE(RegistrationScope::True, neutrino, neutrino);

    /**
     * @brief Apply a cut to select cosmogenic interactions.
     * @details This function applies a cut to select cosmogenic interactions.
     * This cut makes use of the is_neutrino flag in the true interaction
     * object and is intended to be used to identify cosmogenic interactions.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction is a cosmogenic interaction.
     * @note This cut is intended to be used for identifying cosmogenic
     * interactions in truth, which is useful for making background definitions.
     */
    template<class T>
    bool cosmic(const T & obj) { return !neutrino(obj); }
    REGISTER_CUT_SCOPE(RegistrationScope::True, cosmic, cosmic);

    /**
     * @brief Apply a cut to select charged current interactions.
     * @details This function applies a cut to select charged current
     * interactions. This cut makes use of the `current_type` attribute in the
     * true interaction object and is intended to be used to identify charged
     * current interactions.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction is a charged current interaction.
     */
    template<class T>
    bool iscc(const T & obj) { return obj.current_type == 0; }
    REGISTER_CUT_SCOPE(RegistrationScope::True, iscc, iscc);

    /**
     * @brief Apply a cut on the neutrino pdg.
     * @details This function applies a cut to select interactions based on
     * the neutrino pdg
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this is a vector
     * of neutrino pdg codes accepted
     * @return true if the neutrino pdg is one of the specified pdgs.
     */
    template<class T>
    bool is_neutrino_pdg(const T & obj, std::vector<double> params={})
    {
        if(params.empty())
            return true; // No cut applied if no parameters are given.
        return std::find(params.begin(), params.end(), obj.pdg_code) != params.end();
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, is_neutrino_pdg, is_neutrino_pdg);
  
    /**
     * @brief Apply a cut on the interaction mode.
     * @details This function applies a cut to select interactions based on
     * the interaction mode. The interaction mode is stored by Genie as an
     * enumerated category.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this is a vector
     * of interaction modes to select on.
     * @return true if the interaction mode is one of the specified modes.
     */
    template<class T>
    bool is_interaction_mode(const T & obj, std::vector<double> params={})
    {
        if(params.empty())
            return true; // No cut applied if no parameters are given.
        return std::find(params.begin(), params.end(), obj.interaction_mode) != params.end();
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, is_interaction_mode, is_interaction_mode);

    /**
     * @brief Apply a cut on the interaction type.
     * @details This function applies a cut to select interactions based on
     * the interaction type. The interaction type is stored by Genie as an
     * enumerated category.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this is a vector
     * of interaction types to select on.
     * @return true if the interaction type is one of the specified types.
     */
    template<class T>
    bool is_interaction_type(const T & obj, std::vector<double> params={})
    {
        if(params.empty())
            return true; // No cut applied if no parameters are given.
        return std::find(params.begin(), params.end(), obj.interaction_type) != params.end();
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, is_interaction_type, is_interaction_type);

    /**
     * @brief Checks if the primary lepton is mu+ or e+
     * @details This function checks if the primary lepton comes from an
     * anti-neutrino. This is necessary because the current files do not have
     * mctruth neutrino info, only particle truth info. 
     * @param obj the interaction to select on.
     * @return true if the interaction has a primary lepton from an
     * anti-neutrino.
     */
    template<class T>
    bool primary_lepton_from_antineutrino(const T & obj)
    {
        for(const auto & p : obj.particles)
        {
            if((p.pdg_code == -13.0 || p.pdg_code == -11.0) && pvars::primary_classification(p))
                return true;
        }
        return false;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, primary_lepton_from_antineutrino, primary_lepton_from_antineutrino);

    /**
     * @brief Veto interactions whose vertex falls in the ICARUS dangling
     * cable region.
     * @details A region of ICARUS (x > 210.215 cm, y > 60 cm, 290 cm < z <
     * 390 cm) contains a dangling cable that causes anomalous
     * reconstruction. This cut rejects any interaction whose vertex falls
     * in that region.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the vertex is outside the dangling cable region.
     */
    template<class T>
    bool avoid_icarus_dangling_cable(const T & obj)
    {
        return !(obj.vertex[0] > 210.215 && obj.vertex[1] > 60 && (obj.vertex[2] > 290 && obj.vertex[2] < 390));
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, avoid_icarus_dangling_cable, avoid_icarus_dangling_cable);

    /**
     * @brief Veto interactions whose vertex falls in the ICARUS z-gap region.
     * @details A region near |z| < 100 cm in ICARUS exhibits anomalously high
     * rates of poorly-reconstructed interactions ("mystery z-gap"). This cut
     * rejects any interaction whose vertex z-coordinate falls in the range
     * (-100, 100) cm, which is applied on top of the standard fiducial cut
     * when running the pi0 selection.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the vertex z-coordinate is outside (-100, 100) cm.
     */
    template<class T>
    bool avoid_icarus_mystery_zgap(const T & obj)
    {
        return !(obj.vertex[2] > -100 && obj.vertex[2] < 100);
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, avoid_icarus_mystery_zgap, avoid_icarus_mystery_zgap);

    /**
     * @brief Apply a fiducial volume cut; the interaction vertex must be
     * reconstructed within the fiducial volume.
     * @details The fiducial volume cut is applied on the reconstructed
     * interaction vertex upstream in SPINE. The fiducial volume is defined
     * (in a SPINE post-processor) as a 25 cm border around the x and y
     * detector faces, a 50 cm border around the downstream (+) z face, and a
     * 30 cm border around the upstream (-) z face. The fiducial volume is
     * intended to reduce the impact of detector edge effects on the analysis.
     * On ICARUS, the dangling cable region is additionally excluded (see
     * avoid_icarus_dangling_cable).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the vertex is in the fiducial volume.
     */
    template<class T>
    bool fiducial_cut(const T & obj)
    {
        // ICARUS gets special treatment due to the dangling cable.
        if(context::current_detector == caf::Det_t::kICARUS)
            return obj.is_fiducial && avoid_icarus_dangling_cable(obj);
        
        // Standard fiducial cut for SBND.
        return obj.is_fiducial;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, fiducial_cut, fiducial_cut);

    /**
     * @brief Apply a fiducial volume cut on gOres (photons or electrons) based on their first interaction
     * point (FIP) and deposit_sum threshold.
     * @details Classifies an interaction as contained or not based on whether
     * the leading (and sub-leading, if present) gOre's first interaction point
     * lies within the TPC fiducial margin. Only gOres with a deposit_sum
     * at or above 20 MeV are subject to the containment check; gOres below
     * this threshold are treated as contained regardless of their FIP. If no
     * gOres are found in the interaction, the interaction is also treated as
     * contained.
     *
     * The containment check is delegated to @ref pcuts::fip_contained, which
     * insets all six TPC faces by the margin given in @p params[0].
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the inset margin
     * (in cm). It must be given in the TOML, e.g.
     * parameters = [ "@containment_margin" ]; any other number of entries
     * throws std::invalid_argument.
     * @return true if the gOres fip is within fiducial volume
     */
    template<class T>
    bool contained_gore_fip_cut_depot(const T & obj, std::vector<double> params){
        if(params.size() != 1)
            throw std::invalid_argument("contained_gore_fip_cut_depot requires exactly one parameter: the inset margin (cm).");
        size_t lead_gore_index = selectors::leading_depot_gore(obj);
        size_t sub_lead_gore_index = selectors::sub_leading_depot_gore(obj);

        if (lead_gore_index == kNoMatch){
            return true;
        }

        else if (sub_lead_gore_index == kNoMatch) {
            auto & lead_gore(obj.particles[lead_gore_index]);
            if (lead_gore.depositions_sum>=20){
                if (pcuts::fip_contained(lead_gore,params)==1){
                return true;
                }
                else{
                    return false;
                }
            }
            else{
                return true;
            }
        }
        else {
            auto & lead_gore(obj.particles[lead_gore_index]);
            auto & sub_lead_gore(obj.particles[sub_lead_gore_index]);
            if (lead_gore.depositions_sum>=20 && sub_lead_gore.depositions_sum>=20){
                if (pcuts::fip_contained(lead_gore,params)==1 && pcuts::fip_contained(sub_lead_gore,params)==1){
                    return true;
                }
                else{
                    return false;
                }
            }
            else if (lead_gore.depositions_sum>=20){
                if (pcuts::fip_contained(lead_gore,params)==1){
                return true;
                }
                else{
                    return false;
                }
            }
            else{
                return true;
            }
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, contained_gore_fip_cut_depot, contained_gore_fip_cut_depot);
 
    /**
     * @brief Apply a fiducial volume cut on gOres (photons or electrons) based on their first interaction
     * point (FIP) and ke threshold.
     * @details Classifies an interaction as contained or not based on whether
     * the leading (and sub-leading, if present) gOre's first interaction point
     * lies within the TPC fiducial margin. Only gOres with a ke
     * at or above 20 MeV are subject to the containment check; gOres below
     * this threshold are treated as contained regardless of their FIP. If no
     * gOres are found in the interaction, the interaction is also treated as
     * contained.
     *
     * The containment check is delegated to @ref pcuts::fip_contained, which
     * insets all six TPC faces by the margin given in @p params[0].
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the inset margin
     * (in cm). It must be given in the TOML, e.g.
     * parameters = [ "@containment_margin" ]; any other number of entries
     * throws std::invalid_argument.
     * @return true if the gOres fip is within fiducial volume
     */
    template<class T>
    bool contained_gore_fip_cut(const T & obj, std::vector<double> params){
        if(params.size() != 1)
            throw std::invalid_argument("contained_gore_fip_cut requires exactly one parameter: the inset margin (cm).");
        size_t lead_gore_index = selectors::leading_gore(obj);
        size_t sub_lead_gore_index = selectors::sub_leading_gore(obj);

        if (lead_gore_index == kNoMatch){
            return true;
        }

        else if (sub_lead_gore_index == kNoMatch) {
            auto & lead_gore(obj.particles[lead_gore_index]);
            if (lead_gore.ke>=20){
                if (pcuts::fip_contained(lead_gore,params)==1){
                return true;
                }
                else{
                    return false;
                }
            }
            else{
                return true;
            }
        }
        else {
            auto & lead_gore(obj.particles[lead_gore_index]);
            auto & sub_lead_gore(obj.particles[sub_lead_gore_index]);
            if (lead_gore.ke>=20 && sub_lead_gore.ke>=20){
                if (pcuts::fip_contained(lead_gore,params)==1 && pcuts::fip_contained(sub_lead_gore,params)==1){
                    return true;
                }
                else{
                    return false;
                }
            }
            else if (lead_gore.ke>=20){
                if (pcuts::fip_contained(lead_gore,params)==1){
                return true;
                }
                else{
                    return false;
                }
            }
            else{
                return true;
            }
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, contained_gore_fip_cut, contained_gore_fip_cut);

    /**
     * @brief Require the leading gOre's first interaction point (FIP) to be
     * inside a fiducial volume, with an extra upper limit on z.
     * @details The leading gOre's start point must be at least @p params[0]
     * from every TPC face (see @ref pcuts::fip_contained) and have
     * z < @p params[1]. Unlike @ref contained_gore_fip_cut there is no KE
     * threshold: the leading gOre is always checked, and only the leading gOre
     * is checked. Interactions with no gOre fail.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params two entries: the inset margin from every face (cm) and the
     * maximum start z (cm), e.g. parameters = [ 20.0, 450.0 ].
     * @return true if the leading gOre exists and its FIP is fiducial.
     */
    template<class T>
    bool leading_gore_fip_fiducial_cut(const T & obj, std::vector<double> params)
    {
        if(params.size() != 2)
            throw std::invalid_argument("leading_gore_fip_fiducial_cut requires two parameters: the inset margin (cm) and the maximum start z (cm).");
        size_t lead_gore_index = selectors::leading_gore(obj);
        if(lead_gore_index == kNoMatch)
            return false;
        const auto & lead_gore = obj.particles[lead_gore_index];
        return pcuts::fip_contained(lead_gore, {params[0]}) && lead_gore.start_point[2] < params[1];
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, leading_gore_fip_fiducial_cut, leading_gore_fip_fiducial_cut);

    /**
     * @brief Apply a cut to select dirt interactions (vertex outside the TPC).
     * @details Classifies an interaction as a "dirt" event if its vertex lies
     * outside the nominal SBND TPC boundaries, as defined by the constants
     * SBND_XMIN, SBND_XMAX, SBND_YMIN, SBND_YMAX, SBND_ZMIN, and SBND_ZMAX.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction vertex is outside the TPC volume.
     */
    template<class T>
    bool is_dirt(const T & obj) {
        double distance_tpc = 3;
        if(obj.vertex[0] < SBND_XMIN || obj.vertex[0] > SBND_XMAX ||obj.vertex[1] < SBND_YMIN || obj.vertex[1] > SBND_YMAX
                                || obj.vertex[2] < SBND_ZMIN || obj.vertex[2] > SBND_ZMAX )
            return 1;
        else 
            return 0;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, is_dirt, is_dirt);
    /**
     * @brief Apply a containment cut on the entire interaction.
     * @details The containment cut is applied on the entire interaction. The
     * interaction is considered contained if all particles and all spacepoints
     * are contained within 5cm of the detector edges (configured in a SPINE 
     * post-processor). Additionally, no spacepoints are allowed to be
     * reconstructed in a TPC that did not create it. This is an unphysical
     * condition that can occur when a cosmic muon is moved according to an
     * assumed t0 that is very out-of-time.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction is contained.
     */
    template<class T>
    bool containment_cut(const T & obj) { return obj.is_contained; }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, containment_cut, containment_cut);

    /**
     * @brief Apply a user-defined containment cut on the entire interaction.
     * @details The user-defined containment cut is applied on the entire
     * interaction. It checks if all particles are contained within a specified
     * distance from the detector edges. The distance is provided as a
     * parameter.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a vector containing a single parameter for the containment
     * distance.
     * @return true if the interaction is contained within the specified
     * distance from the detector edges.
     */
    template<class T>
    bool user_containment_cut(const T & obj, std::vector<double> params={})
    {
        if(params.size() != 1)
            throw std::invalid_argument("user_containment_cut requires a single parameter for the containment distance.");

        if(!obj.is_contained)
            return false; // Always more strict than the upstream SPINE cut.

        if(context::current_detector == caf::Det_t::kSBND)
        {
            // Bounds are [-200, 200], [-200, 200], [0, 500]
            for(const auto & p : obj.particles)
            {
                if(!std::isnan(pvars::start_x(p)) && !std::isnan(pvars::end_x(p)))
                {
                    if(pvars::start_x(p) < -200 + params[0] || pvars::start_x(p) > 200 - params[0]
                    || pvars::end_x(p) < -200 + params[0] || pvars::end_x(p) > 200 - params[0])
                        return false;
                }
                if(!std::isnan(pvars::start_y(p)) && !std::isnan(pvars::end_y(p)))
                {
                    if(pvars::start_y(p) < -200 + params[0] || pvars::start_y(p) > 200 - params[0]
                    || pvars::end_y(p) < -200 + params[0] || pvars::end_y(p) > 200 - params[0])
                        return false;
                }
                if(!std::isnan(pvars::start_z(p)) && !std::isnan(pvars::end_z(p)))
                {
                    if(pvars::start_z(p) < 0 + params[0] || pvars::start_z(p) > 500 - params[0]
                    || pvars::end_z(p) < 0 + params[0] || pvars::end_z(p) > 500 - params[0])
                        return false;
                }
            }
        }
        else if(context::current_detector == caf::Det_t::kICARUS)
        {
            // Bounds are [61.12, 359.45], [-181.71, 130.59], [-894.95, 894.95]
            // Two cryostats, one at positive x and one at negative x.
            for(const auto & p : obj.particles)
            {
                if(!std::isnan(pvars::start_x(p)) && !std::isnan(pvars::end_x(p)))
                {
                    if((pvars::start_x(p) < 61.12 + params[0] || pvars::start_x(p) > 359.45 - params[0]
                    || pvars::end_x(p) < 61.12 + params[0] || pvars::end_x(p) > 359.45 - params[0])
                    && (pvars::start_x(p) < -359.45 + params[0] || pvars::start_x(p) > -61.12 - params[0]
                    || pvars::end_x(p) < -359.45 + params[0] || pvars::end_x(p) > -61.12 - params[0]))
                        return false;
                }
                if(!std::isnan(pvars::start_y(p)) && !std::isnan(pvars::end_y(p)))
                {
                    if(pvars::start_y(p) < -181.71 + params[0] || pvars::start_y(p) > 130.59 - params[0]
                    || pvars::end_y(p) < -181.71 + params[0] || pvars::end_y(p) > 130.59 - params[0])
                        return false;
                }
                if(!std::isnan(pvars::start_z(p)) && !std::isnan(pvars::end_z(p)))
                {
                    if(pvars::start_z(p) < -894.95 + params[0] || pvars::start_z(p) > 894.95 - params[0]
                    || pvars::end_z(p) < -894.95 + params[0] || pvars::end_z(p) > 894.95 - params[0])
                        return false;
                }
            }
        }
        // Else, return true.
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, user_containment_cut, user_containment_cut);

    /**
     * @brief Apply a user-defined containment cut on the entire interaction,
     * excluding the EE TPC.
     * @details This applies user_containment_cut and then additionally
     * rejects interactions with particles whose start or end point falls in
     * the EE TPC (the ICARUS TPC pair at negative x, beyond the cathode at
     * x = -210.215) -- i.e. the region between the cathode and the far wall
     * (-359.45) that user_containment_cut alone still allows. On SBND, which
     * has no cathode split of this kind, this is equivalent to
     * user_containment_cut.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a vector containing a single parameter for the containment
     * distance.
     * @return true if the interaction is contained within the specified
     * distance from the detector edges, excluding the EE TPC.
     */
    template<class T>
    bool user_containment_cut_filterEE(const T & obj, std::vector<double> params={})
    {
        if(params.size() != 1)
            throw std::invalid_argument("user_containment_cut_filterEE requires a single parameter for the containment distance.");

        if(!obj.is_contained)
            return false; // Always more strict than the upstream SPINE cut.

        if(context::current_detector == caf::Det_t::kSBND)
        {
            // Not relevant for SBND
            return user_containment_cut(obj, params);
        }
        else if(context::current_detector == caf::Det_t::kICARUS)
        {
            // Start from the standard containment bounds, then additionally
            // reject particles whose start or end point falls in the EE TPC:
            // the region between the cathode (x = -210.215) and the far
            // wall (x = -359.45) that user_containment_cut alone still
            // allows.
            if(!user_containment_cut(obj, params))
                return false;

            for(const auto & p : obj.particles)
            {
                if(!std::isnan(pvars::start_x(p)) && !std::isnan(pvars::end_x(p)))
                {
                    if((pvars::start_x(p) < 0 && pvars::start_x(p) < -210.215 + params[0])
                    || (pvars::end_x(p) < 0 && pvars::end_x(p) < -210.215 + params[0]))
                        return false;
                }
            }
        }
        // Else, return true.
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, user_containment_cut_filterEE, user_containment_cut_filterEE);

    /**
     * @brief Apply a cut to select cathode-crossing interactions.
     * @details This cut is intended to be used in analyses that wish to select
     * (or deselect) interactions that cross the cathode. The cathode-crossing 
     * status is determined by checking the sign of the product of particle
     * extrema x-positions for all particles in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction crosses the cathode.
    */
    template<class T>
    bool cathode_crosser(const T & obj)
    {
        for(const auto & p : obj.particles)
        {
            if(!std::isnan(pvars::start_x(p)) && !std::isnan(pvars::end_x(p)))
            {
                if(context::current_detector == caf::Det_t::kSBND)
                {
                    if(pvars::start_x(p) * pvars::end_x(p) < 0)
                        return true;
                }
                else if(context::current_detector == caf::Det_t::kICARUS)
                {
                    if((pvars::start_x(p) < 0 && (pvars::start_x(p) + 210.215) * (pvars::end_x(p) + 210.215) < 0)
                    || (pvars::start_x(p) > 0 && (pvars::start_x(p) - 210.215) * (pvars::end_x(p) - 210.215) < 0))
                        return true;
                }
            }
        }
        return false;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, cathode_crosser, cathode_crosser);

    /**
     * @brief Apply a cut to fiducialize the region around the cathode.
     * @details This cut is intended to be used in analyses that wish to select
     * (or deselect) interactions that occur near the cathode. The
     * fiducialization is applied by checking the x-position of the interaction
     * vertex relative to the cathode position.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a vector optionally containing a single parameter for the
     * fiducialization distance from the cathode in cm. Defaults to 5 cm when
     * not provided.
     * @return true if the interaction is fiducialized.
     */
    template<class T>
    bool fiducialize_cathode(const T & obj, std::vector<double> params={})
    {
        double margin = params.empty() ? 5.0 : params[0];
        if(context::current_detector == caf::Det_t::kSBND)
        {
            // Apply a cut to fiducialize the given distance around the
            // cathode of SBND.
            return std::abs(obj.vertex[0]) > margin;
        }
        else if(context::current_detector == caf::Det_t::kICARUS)
        {
            // Apply a cut to fiducialize the given distance around the
            // cathode of ICARUS.
            return std::abs(std::abs(obj.vertex[0]) - 210.215) > margin;
        }
        else
        {
            // If the detector is not recognized, do not apply any cut.
            return true;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, fiducialize_cathode, fiducialize_cathode);

    template<class T>
    bool fiducial_cut_osc(const T & obj)
    {
        // Apply a cut to within 10 cm of the detector edge in x and y,
        // 15 cm in upstream z, and 100 cm in downstream z.
        if(context::current_detector == caf::Det_t::kSBND)
        {
            // Just the regular fiducial cut for SBND
            return std::abs(obj.vertex[0]) < 190.0
                && std::abs(obj.vertex[1]) < 190.0
                && obj.vertex[2] > 10.0 && obj.vertex[2] < 450.0;

        }
        else if(context::current_detector == caf::Det_t::kICARUS)
        {
            // Regular fiducial cut for ICARUS, plus the dangling cable cut.
            return std::abs(obj.vertex[0]) > 61.12 + 10.0 && std::abs(obj.vertex[0]) < 359.45 - 10.0
                && obj.vertex[1] > -181.71 + 10.0 && obj.vertex[1] < 130.59 - 10.0
                && obj.vertex[2] > -894.95 + 10.0 && obj.vertex[2] < 894.95 - 50.0
                && avoid_icarus_dangling_cable(obj);
        }
        // Else, return true.
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, fiducial_cut_osc, fiducial_cut_osc);

    /**
     * @brief Apply a cut to veto the high-y, high-z region of SBND.
     * @details This cut is intended to be used in analyses that wish to veto
     * the high-y, high-z region of SBND. The high-y, high-z region is the
     * region in positive x where y > 100 cm and z > 250 cm. This region is the
     * subject of some unusual detector effect that hasn't been fully diagnosed
     * at the current date. We apply a cut to veto any activity (has any
     * particle terminating in this region) in this region to mitigate the
     * impact of this effect on analyses.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if no particles in the interaction start or end in the
     * high-y, high-z region.
    */
    template<class T>
    bool veto_sbnd_highy_highz(const T & obj)
    {
        if(context::current_detector == caf::Det_t::kSBND)
        {
            // Apply a cut to veto the high-y, high-z region of SBND.
            bool in_veto_region = false;
            for(const auto & p : obj.particles)
            {
                if((pvars::start_y(p) > 100 && pvars::start_z(p) > 250 && pvars::start_x(p) > 0)
                    || (pvars::end_y(p) > 100 && pvars::end_z(p) > 250 && pvars::end_x(p) > 0))
                {
                    in_veto_region = true;
                    break;
                }
            }
            return !in_veto_region;
        }
        else
        {
            // If the detector is not recognized, do not apply any cut.
            return true;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, veto_sbnd_highy_highz, veto_sbnd_highy_highz);

    template<class T>
    bool neutrino2026_veto(const T & obj)
    {
        if(context::current_detector == caf::Det_t::kSBND)
        {
            // For SBND, we apply the fiducialize_cathode cut, the
            // veto_sbnd_highy_highz cut, and the cathode-crossing cut to veto
            // the regions of the detector that are not well-modeled and not
            // covered by a validated systematic uncertainty. This is intended
            // to be used for Neutrino 2026.
            return fiducialize_cathode(obj) && veto_sbnd_highy_highz(obj) && !cathode_crosser(obj);
        }
        else if(context::current_detector == caf::Det_t::kICARUS)
        {
            // For ICARUS, we apply the fiducialize_cathode cut to veto the
            // region around the cathode that is not well-modeled and not
            // covered by a validated systematic uncertainty. This is intended
            // to be used for Neutrino 2026.
            return fiducialize_cathode(obj);
        }
        else
        {
            // If the detector is not recognized, do not apply any cut.
            return true;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, neutrino2026_veto, neutrino2026_veto);

    /**
     * @brief Apply a cut to reject events that have a non-electron particle that
     * is not contained.
     * @details This cut is intended to be used in analyses that select electrons
     * in the final state and wish to allow for electrons that exit the detector.
     * All other particles in the interaction must be contained.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if all non-electron particles are contained.
     */
    template<class T>
    bool nonelectron_containment_cut(const T & obj)
    {
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) != pvars::kElectron && !pcuts::containment_cut(p))
                return false;
        }
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, nonelectron_containment_cut, nonelectron_containment_cut);

    /**
     * @brief Apply a cut to reject events that have a non-muon particle that
     * is not contained.
     * @details This cut is intended to be used in analyses that select muons
     * in the final state and wish to allow for muons that exit the detector.
     * All other particles in the interaction must be contained, which is
     * consistent with our ability to reconstruct exiting muons using the MCS
     * technique.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if all non-muon particles are contained.
     */
    template<class T>
    bool nonmuon_containment_cut(const T & obj)
    {
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) != pvars::kMuon && !pcuts::containment_cut(p))
                return false;
        }
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, nonmuon_containment_cut, nonmuon_containment_cut);

    /**
     * @brief Apply a cut on the "time containment" of the interaction.
     * @details The time containment cut applies additional restriction that
     * stipulate that all spacepoints must be reconstructed in a feasible TPC.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction is time-contained.
     */
    template<class T>
    bool time_containment_cut(const T & obj) { return obj.is_time_contained; }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, time_containment_cut, time_containment_cut);

    /**
     * @brief Apply a flash time cut on the interaction.
     * @details The flash time cut is applied on the interaction. The flash time
     * is required to be within the beam window, which is expected to be
     * [0 us, 1.6 us] for BNB and [0 us, 9.6 us] for NuMI. This cut is intended
     * to reduce the impact of cosmogenic interactions on analyses.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut.
     * @return true if the interaction has been matched to an in-time flash.
     * @note The switch to the NuMI beam window is applied by the definition of
     * a preprocessor macro (BEAM_IS_NUMI).
     * @note The cut window has been widened to reconcile the beam window as
     * observed in data and simulation.
     */
    template<class T>
    bool flash_cut(const T & obj, std::vector<double> params={})
    {
        if(!valid_flashmatch(obj))
            return false;
        else if(params.size() == 2 && obj.flash_times[0] >= params[0] && obj.flash_times[0] <= params[1])
            return true;
        else if(params.size() !=2)
            return true;
        else
            return false;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, flash_cut, flash_cut);

    /**
     * @brief Base particle multiplicity for a specific multiplicity.
     * @details This function calculates the multiplicity of a specific
     * particle species in an interaction. The particle species is specified by
     * its SPINE PID index. The function counts the number of primary particles
     * of the specified species with a kinetic energy above a given threshold.
     * @tparam obj the interaction to select on.
     * @param mult the desired multiplicity for the specified particle species.
     * @param particle_species the index of the particle species to count.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for the particle to count towards the
     * multiplicity. The first element of the vector is used for this purpose.
     * @return the multiplicity of the specified particle species terminated at
     * some maximum value (the desired multiplicity + 1).
     */
    template<class T>
    size_t particle_multiplicity(const T & obj, size_t mult, size_t particle_species, std::vector<double> params={})
    {
        // Default to a kinetic energy threshold of 0 MeV if no parameters are
        // given.
        if(params.empty())
            params.push_back(0.0);

        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == particle_species && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
            if(count > mult)
                break; // No need to count further.
        }
        return count;
    }


    /**
     * @brief Count particles of a given species above an energy threshold,
     * regardless of primary classification.
     * @details Identical to @ref particle_multiplicity, but does not require
     * particles to be classified as primary.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to inspect.
     * @param mult the multiplicity ceiling; counting stops above this value.
     * @param particle_species the SPINE PID index of the species to count.
     * @param params a single-element vector whose first entry is the minimum
     * kinetic energy (in MeV) for a particle to be counted.
     * @return the number of qualifying particles (primary or otherwise),
     * saturated at @p mult + 1.
     */
    template<class T>
    size_t particle_multiplicity_inclusive(const T & obj, size_t mult, size_t particle_species, std::vector<double> params={})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == particle_species && pvars::ke(p) >= params[0])
                ++count;
            if(count > mult)
                break; // No need to count further.
        }
        return count;
    }  
    
    /**
     * @brief Count particles of a given species above a deposited energy
     * threshold, regardless of primary classification.
     * @details Analogous to @ref particle_multiplicity_inclusive, but uses
     * deposited energy (depositions_sum) rather than kinetic energy (ke) as the
     * threshold criterion. 
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to inspect.
     * @param mult the multiplicity ceiling; counting stops above this value.
     * @param particle_species the SPINE PID index of the species to count.
     * @param params a single-element vector whose first entry is the minimum
     * deposited energy (in MeV) for a particle to be counted.
     * @return the number of qualifying particles, saturated at @p mult + 1.
     */
    template<class T>
    size_t particle_multiplicity_deposited_inclusive(const T & obj, size_t mult, size_t particle_species, std::vector<double> params={})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == particle_species && pvars::total_depositions(p) >= params[0])
                ++count;
            if(count > mult)
                break; // No need to count further.
        }
        return count;
    }

    /**
     * @brief Apply a cut selecting one-or-two-photon topology by kinetic energy.
     * @details Selects interactions consistent with a single observed photon,
     * including cases where two photons are reconstructed but are nearly
     * collinear (opening angle < 20°) and thus consistent with
     * a single forward-going electromagnetic shower. Photon energies are
     * assessed using kinetic energy (ke).
     *
     * Selection logic:
     *  - Exactly one photon with KE ≥ @p params[0]: passes.
     *  - Exactly two photons both with KE ≥ 20 MeV and opening angle < 20°:
     *    passes (treated as a merged/collinear single photon).
     *  - All other cases: fails.
     *
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum photon
     * kinetic energy threshold (in MeV) for the photon count. Defaults
     * to 25 MeV.
     * @return true if the interaction satisfies the one-or-two-photon topology.
     */
    template<class T>
    bool one_or_two_photon_observed_cut(const T & obj, std::vector<double> params={25,})
    {
        size_t lead_phot_index = selectors::leading_photon(obj);
        size_t sub_lead_phot_index = selectors::sub_leading_photon(obj);
        double opening_angle;
        if(lead_phot_index == kNoMatch || sub_lead_phot_index == kNoMatch){
            opening_angle = kNoMatchValue; 
        }
        else
        {
            auto & lead_phot(obj.particles[lead_phot_index]);
            auto & sub_lead_phot(obj.particles[sub_lead_phot_index]);
            if (lead_phot.ke >=20 && sub_lead_phot.ke>=20){
                opening_angle =  std::acos(lead_phot.start_dir[0] * sub_lead_phot.start_dir[0] + lead_phot.start_dir[1] * sub_lead_phot.start_dir[1] + lead_phot.start_dir[2] * sub_lead_phot.start_dir[2]);
            }
            else{
                opening_angle =  kNoMatchValue;
            }
        }
    
        if (particle_multiplicity_inclusive(obj, 1, 0, params) == 1){
            return true;
        }
        else if (particle_multiplicity_inclusive(obj, 2, 0, params) == 2 && opening_angle <0.34906585){
            return true;
        }
        else{
            return false;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, one_or_two_photon_observed_cut, one_or_two_photon_observed_cut);

    /**
     * @brief Apply a cut selecting one-or-two-photon topology by deposited energy.
     * @details Selects interactions consistent with a single observed photon,
     * including cases where two photons are reconstructed but are nearly
     * collinear (opening angle < 20°) and thus consistent with
     * a single forward-going electromagnetic shower. Photon energies are
     * assessed using deposit_sum.
     * 
     * Selection logic:
     *  - Exactly one photon with depositions_sum ≥ @p params[0]: passes.
     *  - Exactly two photons both with depositions_sum ≥ 20 MeV and opening
     *    angle < 20°: passes.
     *  - All other cases: fails.
     *
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum deposited
     * energy threshold (in MeV) for the photon count. Defaults to 25 MeV.
     * @return true if the interaction satisfies the one-or-two-photon topology
     * under the deposited energy criterion.
     */
    template<class T>
    bool one_or_two_photon_deposited_cut(const T & obj, std::vector<double> params={25,})
    {
        size_t lead_phot_index = selectors::leading_depot_photon(obj);
        size_t sub_lead_phot_index = selectors::sub_leading_depot_photon(obj);
        double opening_angle;
        if(lead_phot_index == kNoMatch || sub_lead_phot_index == kNoMatch){
            opening_angle = kNoMatchValue; 
        }
        
        else{
            auto & lead_phot(obj.particles[lead_phot_index]);
            auto & sub_lead_phot(obj.particles[sub_lead_phot_index]);
            if (lead_phot.depositions_sum >=20 && sub_lead_phot.depositions_sum>=20){
                opening_angle =  std::acos(lead_phot.start_dir[0] * sub_lead_phot.start_dir[0] + lead_phot.start_dir[1] * sub_lead_phot.start_dir[1] + lead_phot.start_dir[2] * sub_lead_phot.start_dir[2]);
            }
            else{
                opening_angle =  kNoMatchValue;
            }
        }
    
        if (particle_multiplicity_deposited_inclusive(obj, 1, 0, params) == 1){
            return true;
        }
        else if (particle_multiplicity_deposited_inclusive(obj, 2, 0, params) == 2 && opening_angle <0.34906585){
            return true;
        }
        else{
            return false;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, one_or_two_photon_deposited_cut, one_or_two_photon_deposited_cut);

    /**
     * @brief Apply a cut selecting one-or-two-gOre (photon or electron) topology by deposited energy.
     * @details Selects interactions consistent with a single observed gOre,
     * including cases where two gOres are reconstructed but are nearly
     * collinear (opening angle < 20°) and thus consistent with
     * a single forward-going electromagnetic shower. gOre energies are
     * assessed using deposit_sum.
     * 
     * Selection logic:
     *  - Exactly one gOre with depositions_sum ≥ @p params[0]: passes.
     *  - Exactly two gOres both with depositions_sum ≥ 20 MeV and opening
     *    angle < 20°: passes.
     *  - All other cases: fails.
     *
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum deposited
     * energy threshold (in MeV) for the gOre count. Defaults to 25 MeV.
     * @return true if the interaction satisfies the one-or-two-gOre topology
     * under the deposited energy criterion.
     */
    template<class T>
    bool one_or_two_gore_deposited_cut(const T & obj, std::vector<double> params={25,})
    {
        auto [lead_gore_index, sub_gore_index] = selectors::lead_and_sub_gore_index_depot(obj);
        double opening_angle;

        if(lead_gore_index == kNoMatch || sub_gore_index == kNoMatch){
            opening_angle = kNoMatchValue; 
        }
        
        else{
            auto & lead_gore(obj.particles[lead_gore_index]);
            auto & sub_gore(obj.particles[sub_gore_index]);
            if (lead_gore.depositions_sum >=20 && sub_gore.depositions_sum>=20){
                opening_angle =  bvars::opening_angle(lead_gore, sub_gore);
            }
            else{
                opening_angle =  kNoMatchValue;
            }
        }
        
        int gore_multiplicity = 0;
        gore_multiplicity = gore_multiplicity + particle_multiplicity_deposited_inclusive(obj, 2, 0, params);
        gore_multiplicity = gore_multiplicity + particle_multiplicity_deposited_inclusive(obj, 2, 1, params);
        
        if (gore_multiplicity==1){
            return true;
        }
        else if (gore_multiplicity == 2 && opening_angle <0.34906585){
            return true;
        }
        else{
            return false;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, one_or_two_gore_deposited_cut, one_or_two_gore_deposited_cut);

    /**
     * @brief Apply a cut selecting one-or-two-gOre (photon or electron) topology by kinetic energy.
     * @details Selects interactions consistent with a single observed gOre,
     * including cases where two gOres are reconstructed but are nearly
     * collinear (opening angle < 20°) and thus consistent with
     * a single forward-going electromagnetic shower. gOre energies are
     * assessed using ke.
     * 
     * Selection logic:
     *  - Exactly one gOre with ke ≥ @p params[0]: passes.
     *  - Exactly two gOres both with ke ≥ 20 MeV and opening
     *    angle < 20°: passes.
     *  - All other cases: fails.
     *
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum kinetic
     * energy threshold (in MeV) for the gOre count. Defaults to 25 MeV.
     * @return true if the interaction satisfies the one-or-two-gOre topology
     * under the kinetic energy criterion.
     */
    template<class T>
    bool one_or_two_gore_observed_cut(const T & obj, std::vector<double> params={25,})
    {
        auto [lead_gore_index, sub_gore_index] = selectors::lead_and_sub_gore_index(obj);
        double opening_angle;

        if(lead_gore_index == kNoMatch || sub_gore_index == kNoMatch){
            opening_angle = kNoMatchValue; 
        }
        
        else{
            auto & lead_gore(obj.particles[lead_gore_index]);
            auto & sub_gore(obj.particles[sub_gore_index]);
            if (lead_gore.ke >=20 && sub_gore.ke>=20){
                opening_angle =  bvars::opening_angle(lead_gore, sub_gore);
            }
            else{
                opening_angle =  kNoMatchValue;
            }
        }
        
        int gore_multiplicity = 0;
        gore_multiplicity = gore_multiplicity + particle_multiplicity_inclusive(obj, 2, 0, params);
        gore_multiplicity = gore_multiplicity + particle_multiplicity_inclusive(obj, 2, 1, params);
        
        if (gore_multiplicity==1){
            return true;
        }
        else if (gore_multiplicity == 2 && opening_angle <0.34906585){
            return true;
        }
        else{
            return false;
        }
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, one_or_two_gore_observed_cut, one_or_two_gore_observed_cut);

    /**
     * @brief Apply a cut requiring exactly one gOre (photon or electron) by
     * kinetic energy.
     * @details Counts all particles (primary or otherwise) identified as a
     * photon or an electron with kinetic energy (ke) at or above
     * @p params[0], and requires exactly one. This is the strict counterpart
     * of @ref one_or_two_gore_observed_cut: two collinear gOres do not pass.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum kinetic
     * energy threshold (in MeV) for a gOre to be counted. Defaults to 25 MeV.
     * @return true if the interaction has exactly one gOre above threshold.
     */
    template<class T>
    bool single_gore_observed_cut(const T & obj, std::vector<double> params={25,})
    {
        size_t gore_multiplicity = particle_multiplicity_inclusive(obj, 1, pvars::kPhoton, params)
                                 + particle_multiplicity_inclusive(obj, 1, pvars::kElectron, params);
        return gore_multiplicity == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_gore_observed_cut, single_gore_observed_cut);

    /**
     * @brief Apply a cut requiring zero gOres (photons or electrons) above
     * threshold, regardless of primary classification.
     * @details Counts all particles (primary or otherwise) identified as a
     * photon or an electron with kinetic energy (ke) at or above
     * @p params[0], and requires the combined count to be zero. This is the
     * inclusive gOre veto counterpart of @ref single_gore_observed_cut, and is
     * equivalent to requiring both photon_multiplicity_inclusive and
     * electron_multiplicity_inclusive to be zero.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum kinetic
     * energy (in MeV) for a gOre to cause a veto. Defaults to 25 MeV.
     * @return true if the interaction has no gOres above threshold.
     */
    template<class T>
    bool no_gore_inclusive(const T & obj, std::vector<double> params={25.0,})
    {
        size_t gore_multiplicity = particle_multiplicity_inclusive(obj, 0, pvars::kPhoton, params)
                                 + particle_multiplicity_inclusive(obj, 0, pvars::kElectron, params);
        return gore_multiplicity == 0;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_gore_inclusive, no_gore_inclusive);

    /**
     * @brief Apply a cut requiring exactly one semantic shower by kinetic
     * energy.
     * @details Counts all particles (primary or otherwise) whose semantic type
     * is 0 (shower) and whose kinetic energy (ke) is at or above @p params[0],
     * and requires exactly one. The PID is not used, so this differs from
     * @ref single_gore_observed_cut wherever the semantic segmentation and the
     * PID disagree. See @ref vars::shower_multiplicity_inclusive for the
     * matching variable.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum kinetic
     * energy threshold (in MeV) for a shower to be counted. Defaults to 25 MeV.
     * @return true if the interaction has exactly one shower above threshold.
     */
    template<class T>
    bool single_shower_observed_cut(const T & obj, std::vector<double> params={25,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::semantic_type(p) == 0 && pvars::ke(p) >= params[0])
                ++count;
            if(count > 1)
                break; // No need to count further.
        }
        return count == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_shower_observed_cut, single_shower_observed_cut);

    /**
     * @brief Binding for a single particle photon multiplicity cut.
     * @details This function binds the single particle multiplicity cut for
     * photons, which corresponds to the index 0 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a photon to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a single primary photon.
     */
    template<class T>
    bool single_photon(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 1, 0, params) == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_photon, single_photon);

    /**
     * @brief Binding for a double particle photon multiplicity cut.
     * @details This function binds the double particle multiplicity cut for
     * photons, which corresponds to the index 0 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a photon to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a double primary photon.
     */
    template<class T>
    bool double_photon(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 2, 0, params) == 2;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, double_photon, double_photon);


    /**
     * @brief Require the diphoton invariant mass to lie within a specified window.
     * @details Selects the best photon pair using the pi0_photon_pair biselector,
     * then computes the diphoton invariant mass as sqrt(2 ke0 ke1 (1 - cos theta)),
     * where the opening angle is determined from the vertex-to-shower-start unit
     * vectors for reconstructed particles and from momentum unit vectors for true
     * particles. The interaction fails the cut if no valid photon pair exists or
     * if the invariant mass falls outside [params[0], params[1]).
     * The KE estimator respects the current pvars::calofn<T> setting.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params params[0] lower mass bound (MeV), params[1] upper mass bound (MeV).
     *               Defaults to [60, 300) MeV.
     * @return true if a valid photon pair exists and its invariant mass is in [params[0], params[1]).
     */
    template<class T>
    bool valid_pi0_mass_cut(const T & obj, std::vector<double> params={60.0, 300.0})
    {
        auto [i0, i1] = biselectors::pi0_photon_pair(obj);
        if(i0 == kNoMatch || i1 == kNoMatch) return false;
        const auto & p0 = obj.particles[i0];
        const auto & p1 = obj.particles[i1];
        double vx = obj.vertex[0], vy = obj.vertex[1], vz = obj.vertex[2];
        double ke0 = pvars::calo_ke(p0), ke1 = pvars::calo_ke(p1);
        double ct   = bvars::pi0_opening_costheta_impl(p0, p1, vx, vy, vz);
        double mass = std::sqrt(2.0 * ke0 * ke1 * (1.0 - ct));
        return mass >= params[0] && mass < params[1];
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, valid_pi0_mass_cut, valid_pi0_mass_cut);

    /**
     * @brief Binding for a single particle electron multiplicity cut.
     * @details This function binds the single particle multiplicity cut for
     * electrons, which corresponds to the index 1 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for an electron to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a single primary electron.
     */
    template<class T>
    bool single_electron(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 1, 1, params) == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_electron, single_electron);

    /**
     * @brief Binding for a two particle electron multiplicity cut.
     * @details This function binds the two particle multiplicity cut for
     * electrons, which corresponds to the index 1 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for an electron to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a two primary electrons.
     */
    template<class T>
    bool double_electron(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 2, 1, params) == 2;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, double_electron, double_electron);


    /**
     * @brief Binding for a single particle muon multiplicity cut.
     * @details This function binds the single particle multiplicity cut for
     * muons, which corresponds to the index 2 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a muon to count towards the multiplicity.
     * Defaults to 143.425 MeV, which corresponds to a muon of length 50 cm
     * (assuming the muon stops).
     * @return true if the interaction has a single primary muon.
     */
    template<class T>
    bool single_muon(const T & obj, std::vector<double> params={143.425,})
    {
        return particle_multiplicity(obj, 1, 2, params) == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_muon, single_muon);

    /**
     * @brief Binding for a single particle pion multiplicity cut.
     * @details This function binds the single particle multiplicity cut for
     * charged pions, which corresponds to the index 3 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a pion to count towards the multiplicity.
     * Defaults to 25 MeV.
     * @return true if the interaction has a single primary charged pion.
     */
    template<class T>
    bool single_pion(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 1, 3, params) == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_pion, single_pion);

    /**
     * @brief Binding for a single particle proton multiplicity cut.
     * @details This function binds the single particle multiplicity cut for
     * protons, which corresponds to the index 4 in the
     * @ref utilities::count_primaries function.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a proton to count towards the multiplicity.
     * Defaults to 50 MeV.
     * @return true if the interaction has a single primary proton.
     */
    template<class T>
    bool single_proton(const T & obj, std::vector<double> params={50.0,})
    {
        return particle_multiplicity(obj, 1, 4, params) == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_proton, single_proton);

    /**
     * @brief Binding for zero particle photon multiplicity cut (negation of
     * nonzero_particle_multiplicity).
     * @details This function binds the nonzero particle multiplicity cut for
     * photons, which corresponds to the index 0 in the
     * @ref utilities::count_primaries function. The negation of this
     * function is used to select interactions with no primary photons.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a photon to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a nonzero primary photon.
     */
    template<class T>
    bool no_photons(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 0, 0, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_photons, no_photons);

    /**
     * @brief Binding for zero particle electron multiplicity cut (negation of
     * nonzero_particle_multiplicity).
     * @details This function binds the nonzero particle multiplicity cut for
     * electrons, which corresponds to the index 1 in the
     * @ref utilities::count_primaries function. The negation of this
     * function is used to select interactions with no primary electrons.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for an electron to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a nonzero primary electron.
     */
    template<class T>
    bool no_electrons(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 0, 1, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_electrons, no_electrons);

    /**
     * @brief Apply a cut requiring zero electrons above threshold, regardless of
     * primary classification.
     * @details Selects interactions that contain no electrons (primary or
     * otherwise) with kinetic energy at or above @p params[0]. This is the
     * inclusive variant of @ref no_electrons, useful when the primary
     * classification is not enforced.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum electron
     * kinetic energy (in MeV) that would cause a veto. Defaults to 25.0 MeV.
     * @return true if the interaction has no electrons above threshold.
     */
    template<class T>
    bool no_electrons_inclusive(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity_inclusive(obj, 0, 1, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_electrons_inclusive, no_electrons_inclusive);

    /**
     * @brief Apply a cut requiring zero muons above threshold, regardless of
     * primary classification.
     * @details Selects interactions that contain no muons (primary or otherwise)
     * with kinetic energy at or above @p params[0]. This is the inclusive
     * variant of @ref no_muons, useful when primary classification is not
     * enforced.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum muon
     * kinetic energy (in MeV) that would cause a veto. Defaults to 25.0 MeV.
     * @return true if the interaction has no muons above threshold.
     */
    template<class T>
    bool no_muon_inclusive(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity_inclusive(obj, 0, 2, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_muon_inclusive, no_muon_inclusive);

    /**
     * @brief Apply a cut requiring zero charged pions above threshold, regardless
     * of primary classification.
     * @details Selects interactions that contain no charged pions (primary or
     * otherwise) with kinetic energy at or above @p params[0]. This is the
     * inclusive variant of @ref no_charged_pions, useful when primary
     * classification is not enforced.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum pion
     * kinetic energy (in MeV) that would cause a veto. Defaults to 25.0 MeV.
     * @return true if the interaction has no charged pions above threshold.
     */
    template<class T>
    bool no_charged_pions_inclusive(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity_inclusive(obj, 0, 3, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_charged_pions_inclusive, no_charged_pions_inclusive);


    /**
     * @brief Apply a cut requiring zero protons above threshold, regardless of
     * primary classification.
     * @details Selects interactions that contain no protons (primary or
     * otherwise) with kinetic energy at or above @p params[0]. This is the
     * inclusive variant of @ref no_protons, useful when primary classification
     * is not enforced.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params a single-element vector whose entry is the minimum proton
     * kinetic energy (in MeV) that would cause a veto. Defaults to 25.0 MeV.
     * @return true if the interaction has no protons above threshold.
     */
    template<class T>
    bool no_proton_inclusive(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity_inclusive(obj, 0, 4, params) == 0;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_proton_inclusive, no_proton_inclusive);

    /**
     * @brief Binding for zero particle muon multiplicity cut (negation of
     * nonzero_particle_multiplicity).
     * @details This function binds the nonzero particle multiplicity cut for
     * muons, which corresponds to the index 2 in the
     * @ref utilities::count_primaries function. The negation of this
     * function is used to select interactions with no primary muons.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a muon to count towards the
     * multiplicity. Defaults to 143.425 MeV, which corresponds to a muon of
     * length 50 cm (assuming the muon stops).
     * @return true if the interaction has a nonzero primary muon.
     */

    template<class T>
    bool no_muons(const T & obj, std::vector<double> params={143.425,})
    {
        return particle_multiplicity(obj, 0, 2, params) == 0;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_muons, no_muons);

    /**
     * @brief Binding for zero particle pion multiplicity cut (negation of
     * nonzero_particle_multiplicity).
     * @details This function binds the nonzero particle multiplicity cut for
     * charged pions, which corresponds to the index 3 in the
     * @ref utilities::count_primaries function. The negation of this
     * function is used to select interactions with no primary charged pions.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a pion to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return true if the interaction has a nonzero primary charged pion.
     */
    template<class T>
    bool no_charged_pions(const T & obj, std::vector<double> params={25.0,})
    {
        return particle_multiplicity(obj, 0, 3, params) == 0;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_charged_pions, no_charged_pions);

    /**
     * @brief Binding for zero particle proton multiplicity cut (negation of
     * nonzero_particle_multiplicity).
     * @details This function binds the nonzero particle multiplicity cut for
     * protons, which corresponds to the index 4 in the
     * @ref utilities::count_primaries function. The negation of this
     * function is used to select interactions with no primary protons.
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a proton to count towards the
     * multiplicity. Defaults to 50 MeV.
     * @return true if the interaction has a nonzero primary proton.
     */
    template<class T>
    bool no_protons(const T & obj, std::vector<double> params={50.0,})
    {
        return particle_multiplicity(obj, 0, 4, params) == 0;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, no_protons, no_protons);

    /**
     * @brief Cut to select interactions with more than one proton.
     * @details This function applies a cut to select interactions with
     * more than one proton (N > 1). This is complementary to the single_proton
     * cut.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has more than one proton.
     */
    template<class T>
    bool multiproton(const T & obj, std::vector<double> params={50.0,})
    {
        return particle_multiplicity(obj, 1, 4, params) > 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, multiproton, multiproton);

    /**
     * @brief Cut to select interactions with a single Michel electron.
     * @details This function applies a cut to select interactions with a
     * single Michel electron.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * number of depositions for a Michel to count towards the multiplicity. 
     * Defaults to 10.
     * @return true if the interaction has a single Michel electron.
     */
    template<class T>
    bool single_michel(const T & obj, std::vector<double> params={10.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::semantic_type(p) == 2 && p.size > params[0])
                ++count;
            if(count > 1)
                break; // No need to count further.
        }
        return count == 1;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, single_michel, single_michel);
    
    /**
     * @brief Cut to select interactions with a Michel electron attached to the
     * end of a muon track.
     * @details This function applies a cut to select interactions with a
     * single Michel electron that has a start point within some distance 
     * threshold from the endpoints of a muon track. Checks both endpoint and
     * startpoint, in case of track flipping.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut. In this case, this sets the
     * distance between the Michel and muon, the Michel's min # of depositions, 
     * and the muon KE threshold.
     * @return true if the interaction has a Michel electron attached to the
     * "end" of the selected muon track.
    */
    template<class T>
    bool michel_attached_muon(const T & obj, std::vector<double> params={})
    {
        // Check that the parameters are given; if not, apply default values.
        if(params.size() < 3)
        {
            params.resize(3);
            params[0] = 10.0;    // Minimum number of depositions for the Michel electron
            params[1] = 143.425; // Muon KE threshold (corresponds to 50 cm track length)
            params[2] = 10.0;    // Distance threshold between Michel and muon start/end points
        }

        for(const auto & p : obj.particles)
        {
            if(pvars::semantic_type(p) != 2 || p.size < params[0])
                continue; // Not target Michel

            for(const auto & p2 : obj.particles)
            {
                if(pvars::pid(p2) != 2 || !pvars::primary_classification(p2) || pvars::ke(p2) < params[1])
                    continue; // Not target muon

                float dx = pvars::start_x(p) - pvars::end_x(p2);
                float dy = pvars::start_y(p) - pvars::end_y(p2);
                float dz = pvars::start_z(p) - pvars::end_z(p2);
                float dist = std::sqrt(dx * dx + dy * dy + dz * dz);

                float dx_flip = pvars::start_x(p) - pvars::start_x(p2);
                float dy_flip = pvars::start_y(p) - pvars::start_y(p2);
                float dz_flip = pvars::start_z(p) - pvars::start_z(p2);
                float dist_flip = std::sqrt(dx_flip * dx_flip + dy_flip * dy_flip + dz_flip * dz_flip);

                if(dist < params[2] || dist_flip < params[2])
                    return true; // Michel is attached to muon
            }
        }

        return false;
    }

    REGISTER_CUT_SCOPE(RegistrationScope::Reco, michel_attached_muon, michel_attached_muon);    

    /**
    * @brief Apply a cut on particle multiplicity with configurable species and count.
    * @details This function applies a cut based on the multiplicity of a specific
    * particle species. The particle species and desired multiplicity are specified
    * via the parameters vector. This allows for flexible multiplicity cuts without
    * needing to define separate functions for each combination.
    * @tparam T the type of interaction (true or reco).
    * @param obj the interaction to select on.
    * @param params the parameters for the cut:
    *   - params[0]: minimum desired multiplicity (converted to size_t)
    *   - params[1]: particle species index (0=photon, 1=electron, 2=muon, 3=pion, 4=proton)
    *   - params[2]: kinetic energy threshold in MeV (optional, defaults to 0.0)
    * @return true if the interaction has exactly the specified multiplicity of the
    * specified particle species above the energy threshold.
    */
    template<class T>
    bool has_particle_multiplicity(const T & obj, std::vector<double> params={1.0, 2.0, 0.0})
    {
        if(params.size() < 2)
        {
            throw std::runtime_error("has_particle_multiplicity requires at least 2 parameters: [multiplicity, particle_species, (optional) ke_threshold]");
        }
        
        size_t desired_mult = static_cast<size_t>(params[0]);
        size_t particle_species = static_cast<size_t>(params[1]);
        double ke_threshold = (params.size() >= 3) ? params[2] : 0.0;
        
        std::vector<double> threshold_params = {ke_threshold};
        size_t actual_mult = particle_multiplicity(obj, 1, particle_species, threshold_params);
        
        return actual_mult >= desired_mult;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, has_particle_multiplicity, has_particle_multiplicity);

    /**
     * @brief Apply a cut on the number of identified primary tracks.
     * @details Counts primary particles with a semantic type of 1 (track).
     * This is a PID-species-agnostic analogue of @ref has_particle_multiplicity,
     * intended for pre-selections that study the impact of PID-based cuts
     * downstream. No requirement is made on a particle's proximity to the
     * interaction vertex.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @param params the parameters for the cut:
     *   - params[0]: minimum desired track count (default 2.0)
     * @return true if the interaction has at least params[0] identified
     * primary tracks.
     */
    template<class T>
    bool track_multiplicity(const T & obj, std::vector<double> params={2.0})
    {
        size_t desired_mult = static_cast<size_t>(params[0]);

        size_t count(0);
        for(size_t i(0); i < obj.particles.size(); ++i)
        {
            const auto & p = obj.particles[i];
            if(pvars::semantic_type(p) != 1 || !pvars::primary_classification(p))
                continue;
            ++count;
        }
        return count >= desired_mult;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, track_multiplicity, track_multiplicity);

    /**
     * @brief Cut to select interactions with an identified longest track.
     * @details Checks that @ref selectors::longest_track finds a valid
     * particle (a particle with a semantic type of 1, i.e. a track).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has an identified longest track.
     */
    template<class T>
    bool is_longest_track(const T & obj)
    {
        return selectors::longest_track(obj) != kNoMatch;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, is_longest_track, is_longest_track);

    /**
     * @brief Cut to select interactions with an identified second longest track.
     * @details Checks that @ref selectors::second_longest_track finds a
     * valid particle (a particle with a semantic type of 1, i.e. a track).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has an identified second longest track.
     */
    template<class T>
    bool is_second_longest_track(const T & obj)
    {
        return selectors::second_longest_track(obj) != kNoMatch;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, is_second_longest_track, is_second_longest_track);

    /**
     * @brief Cut to select interactions with an identified third longest track.
     * @details Checks that @ref selectors::third_longest_track finds a
     * valid particle (a particle with a semantic type of 1, i.e. a track).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has an identified third longest track.
     */
    template<class T>
    bool is_third_longest_track(const T & obj)
    {
        return selectors::third_longest_track(obj) != kNoMatch;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, is_third_longest_track, is_third_longest_track);

    /**
     * @brief Cut to select longest track length below a threshold.
     * @details This function applies a cut to select interactions with a
     * longest track length below a specified threshold.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction's longest track length is below the threshold.
    */
    template<class T>
    bool track_length(const T & obj, std::vector<double> params={25.0})
    {

        if(params.size() < 1)
        {
            throw std::runtime_error("track_length requires at least 1 parameter: [threshold]");
        }

        float maxLen = -1;
        size_t longest_track_idx = kNoMatch;
        for (size_t i = 0; i < obj.particles.size(); ++i) {
            const auto & p = obj.particles[i];
            if (pvars::semantic_type(p) != 1) continue;
            if (pvars::length(p) > maxLen) {
                maxLen = pvars::length(p);
                longest_track_idx = i;
            }
        }
    
        if(longest_track_idx == kNoMatch) return true;
        
        return pvars::length(obj.particles[longest_track_idx]) < params[0];
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, track_length, track_length);

    /**
     * @brief Cut to select interactions with leading electron dE/dx below a threshold.
     * @details This function applies a cut to select interactions with a
     * leading electron dE/dx below a specified threshold.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has a leading electron with dE/dx below the threshold.
    */
    template<class T>
    bool particle_dedx(const T & obj, std::vector<double> params={0.0,})
    {   
        size_t i = selectors::leading_electron(obj);
        if (i == kNoMatch) return false;
        const auto & p = obj.particles[i];
        bool pass = (double)p.start_dedx < params[0] && (double)p.start_dedx >= 0;
        return pass;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Reco, particle_dedx, particle_dedx);

    /**
     * @brief Cut to select interactions with a leading electron vertex distance below a threshold.
     * @details This function applies a cut to select interactions with a
     * leading electron vertex distance below a specified threshold.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to select on.
     * @return true if the interaction has a leading electron with vertex distance below the threshold.
    */
    template<class T>
    bool vertex_distance_cut(const T & obj, std::vector<double> params={0.0,})
    {   
        size_t i = selectors::leading_electron(obj);
        if (i == kNoMatch) return false;
        const auto & p = obj.particles[i];
        return p.vertex_distance >= 0 ? p.vertex_distance < params[0] : false;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Reco, vertex_distance_cut, vertex_distance_cut);

    /**
     * @brief Cut to select interactions with a specific neutrino PDG code.
     * @details This function applies a cut to select interactions with a
     * specific neutrino PDG code.
     * @tparam T the type of interaction (true).
     * @param obj the interaction to select on.
     * @return true if the interaction has a neutrino matching the given PDG code.
    */
    template<class T>
    bool neutrino_pdg(const T & obj, std::vector<double> params={12.0})
    {
        for (const auto & pdg : params)
        {
            if (obj.pdg_code == pdg)
                return true;
        }
        return false;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::True, neutrino_pdg, neutrino_pdg);

}
#endif
