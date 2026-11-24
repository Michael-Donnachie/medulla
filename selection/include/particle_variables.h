/**
 * @file particle_variables.h
 * @brief Header file for definitions of variables which act on single
 * particles.
 * @details This file contains definitions of variables which act on single
 * particles. Each variable is implemented as a function which takes a particle
 * object as an argument and returns a double. These variables are intended to
 * be used to define more complex variables which act on interactions.
 * @author mueller@fnal.gov
*/
#ifndef PARTICLE_VARIABLES_H
#define PARTICLE_VARIABLES_H
#define ELECTRON_MASS 0.5109989461
#define MUON_MASS 105.6583745
#define PION_MASS 139.57039
#define PROTON_MASS 938.2720813

#include "include/particle_utilities.h"
#include "scorers.h"

/**
 * @namespace pvars
 * @brief Namespace for organizing generic variables which act on single
 * particles.
 * @details This namespace is intended to be used for organizing variables which
 * act on single particles. Each variable is implemented as a function which
 * takes a particle object as an argument and returns a double. The function
 * should be templated on the type of particle object if the variable is
 * intended to be used on both true and reconstructed particles.
 * @note The namespace is intended to be used in conjunction with the
 * vars namespace, which is used for organizing variables which act on
 * interactions.
 */
namespace pvars
{
    /**
     * @brief Variable for the particle's primary classification.
     * @details This variable returns the primary classification of the particle.
     * The primary classification is determined upstream in the SPINE
     * reconstruction and is based on the softmax scores of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the primary classification of the particle.
     */
    template<class T>
    double primary_classification(const T & p)
    {
        if constexpr (std::is_same_v<T, caf::SRParticleTruthDLPProxy>)
            return p.is_primary ? 1 : 0;
        else
            return (*primfn)(p);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, primary_classification, primary_classification);
    
    /**
     * @brief Variable for the particle's PID.
     * @details This variable returns the PID of the particle. The PID is
     * determined by the softmax scores of the particle. This function uses the
     * configured PID function, which can be set by the user in the
     * configuration file.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the PID of the particle.
     */
    template<class T>
    double pid(const T & p)
    {
        if constexpr (std::is_same_v<T, caf::SRParticleTruthDLPProxy>)
            return p.pid;
        else
            return (*pidfn)(p);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, pid, pid);

    /**
     * @brief Variable for the semantic type of the particle.
     * @details This variable returns the semantic type of the particle. The
     * semantic type is determined by majority-vote of the pixel-level semantic
     * segmentation of the particle. The semantic types are defined as follows:
     * 0: shower, 1: track, 2: Michel electron, 3: delta electron,
     * 4: low-energy, 5: ghost, and -1: unknown.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the semantic type of the particle.
     */
    template<class T>
    double semantic_type(const T & p)
    {
        return p.shape;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, semantic_type, semantic_type);

    /**
     * @brief Variable for whether the particle has been matched to its
     * truth/reco counterpart.
     * @details Returns 1 if the particle has been successfully matched to a
     * corresponding reconstructed (for true particles) or true (for reco
     * particles) particle by the SPINE matching algorithm, and 0 otherwise.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return 1 if the particle is matched, 0 otherwise.
     */
    template<class T>
    double is_matched_particle(const T & p)
    {
        return p.is_matched;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, is_matched_particle, is_matched_particle);

    /**
     * @brief Variable for the dense integer ID of the particle within its
     * parent event.
     * @details Returns the particle's event-local integer identifier, which
     * is assigned as a dense enumeration starting from 0 within each event.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the integer ID of the particle within the event.
     */
    template<class T>
    double particle_id(const T & p)
    {
        return p.id;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, particle_id, particle_id);


    /**
     * @brief Variable for the total energy deposited by the
     * particle, excluding ghost hits.
     * @details Returns the sum of energy depositions across all spacepoints
     * belonging to the particle, after ghost point removal. Ghost points are
     * artefacts of the 3D reconstruction that do not correspond to real energy
     * depositions. This quantity (depositions_sum) is the primary
     * reco-level energy observable for shower-like particles and is used in
     * deposited-energy-based selections as an alternative to kinetic energy.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the total non-ghost energy deposition of the particle in MeV.
     */
    template<class T>
    double total_depositions(const T & p )
    {
        return p.depositions_sum;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, total_depositions, total_depositions);

    /**
     * @brief Variable for the total true energy deposited by the particle
     * as recorded by Geant4.
     * @details Returns the sum of true energy depositions from the Geant4
     * simulation (depositions_g4_sum) across all spacepoints belonging to
     * the particle. 
     * @tparam T the type of particle (true only)
     * @param p the particle to apply the variable on.
     * @return the total Geant4 energy deposition of the particle in MeV.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double total_g4_depostions(const T & p )
    {
        return p.depositions_g4_sum;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, total_g4_depostions, total_g4_depostions);

    /**
     * @brief Variable for the neutrino ID of the true particle.
     * @details Index of the neutrino (in the MCTruth list) that produced the
     * particle: -1 if it is not from a neutrino (e.g. a cosmic), 0 for the
     * first neutrino, 1 for the second, etc. Compare with the interaction-level
     * neutrino_id to tell whether a particle came from the same neutrino.
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the neutrino ID of the particle.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double nu_id(const T & p)
    {
        return p.nu_id;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, nu_id, nu_id);

    /**
     * @brief Variable for the PDG code of the true particle.
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the PDG code of the particle.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double pdg_code(const T & p)
    {
        return p.pdg_code;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, pdg_code, pdg_code);

    /**
     * @brief Variable for the PDG code of the true particle's parent.
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the PDG code of the parent particle.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double parent_pdg_code(const T & p)
    {
        return p.parent_pdg_code;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, parent_pdg_code, parent_pdg_code);

    /**
     * @brief Variable for the PDG code of the true particle's ancestor (the
     * primary particle its Geant4 ancestry traces back to).
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the PDG code of the ancestor particle.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double ancestor_pdg_code(const T & p)
    {
        return p.ancestor_pdg_code;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, ancestor_pdg_code, ancestor_pdg_code);

    /**
     * @brief Variable for the total true energy deposited by the particle
     * along its trajectory, as stored in the CAF truth record.
     * @details Returns the energy_deposit field from the true particle record,
     * 
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the total trajectory energy deposit of the particle in MeV.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double energy_deposition(const T & p )
    {
        return p.energy_deposit;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, energy_deposition, energy_deposition);

    /**
     * @brief Variable for the number of reconstructed fragments belonging to
     * the particle.
     * @details A particle in SPINE may be composed of multiple disconnected
     * fragments — contiguous clusters of spacepoints that are grouped together
     * into a single particle object. This variable returns the number of such
     * fragments (num_fragments).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the number of fragments comprising the particle.
     */
    template<class T>
    double number_fragments(const T & p )
    {
        return p.num_fragments;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, number_fragments, number_fragments);

    /**
     * @brief Variable for the ID of the first fragment belonging to the
     * particle.
     * @details Returns the identifier of the first entry in the particle's
     * fragment_ids list. Fragment IDs refer to the individual contiguous
     * spacepoint clusters that have been merged to form the particle object.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the ID of the first fragment of the particle.
     * @note Accessing this variable is only safe if the particle has at least
     * one fragment (i.e. num_fragments > 0).
     */
    template<class T>
    double first_fragment(const T & p )
    {
        return p.fragment_ids[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, first_fragment, first_fragment);

    /**
     * @brief Variable for the number of voxels belonging to the true particle.
     * @details Returns the number of voxels (3D image cells) associated with
     * the true particle in the Geant4 simulation. This is the truth-level
     * analogue of the reconstructed particle size and can be used to assess
     * how well the reconstructed spacepoint count (p.size) agrees with the
     * true extent of the particle, or to define truth-level size thresholds
     * for efficiency studies.
     * @tparam T the type of particle (true only).
     * @param p the particle to apply the variable on.
     * @return the number of true voxels belonging to the particle.
     * @note This variable is only registered and valid for true particles.
     */
    template<class T>
    double number_voxels(const T & p)
    {
        return p.num_voxels;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, number_voxels, number_voxels);

    /**
     * @brief Variable for the size of the particle, defined as the number of
     * spacepoints.
     * @details Returns the number of reconstructed spacepoints belonging to
     * the particle (p.size). This is the primary reco-level measure of
     * particle extent and is used as a proxy for track length or shower size
     * in size-based selection cuts (see @ref pcuts::size_cut).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the number of spacepoints in the particle.
     */
    template<class T>
    double part_size(const T & p)
    {
        return p.size;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, part_size, part_size);


    /**
     * @brief Variable for the best-match IoU of the particle.
     * @details The best-match IoU is the intersection over union of the
     * points belonging to a pair of reconstructed and true particles. The
     * best-match IoU is calculated upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the best-match IoU of the particle.
     */
    template<class T>
    double iou(const T & p)
    {
        if(p.match_ids.size() > 0)
            return p.match_overlaps[0];
        else 
            return PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, iou, iou);

    /**
     * @brief Variable for the SPINE particle index within its parent interaction.
     * @details The ID is assigned upstream in the SPINE reconstruction and is
     * unique within a given interaction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the particle index.
     */
    template<class T>
    double id(const T & p)
    {
        return p.id;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, id, id);

    /**
     * @brief Variable for the SPINE interaction index of the parent interaction.
     * @details The interaction index is assigned upstream in the SPINE reconstruction and is
     * unique within a given event.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the interaction index of the parent interaction.
     */
    template<class T>
    double interaction_id(const T & p)
    {
        return p.interaction_id;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, interaction_id, interaction_id);

    /**
     * @brief Variable for the best-match particle index in the counterpart collection.
     * @details Returns the index of the highest-overlap matched particle
     * (reco→true or true→reco) as assigned by the SPINE post-processor.
     * Returns PLACEHOLDERVALUE when no match exists.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the matched particle index, or PLACEHOLDERVALUE.
     */
    template<class T>
    double match_id(const T & p)
    {
        if(p.match_ids.size() > 0)
            return p.match_ids[0];
        else
            return PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, match_id, match_id);

    /**
     * @brief Variable for the containment status of the particle.
     * @details The containment status is determined upstream in the SPINE
     * reconstruction and is based on the set of all points in the particle,
     * which must be contained within the volume of the TPC that created them.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the containment status of the particle.
     */
    template<class T>
    double containment(const T & p) { return p.is_contained; }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, containment, containment);

    /**
     * @brief Variable for the mass of the particle.
     * @details The mass of the particle is determined by the PID of the
     * particle. This couples the PID to the mass of the particle, so it is
     * necessary to use the appropriate PID function rather than the in-built
     * PID attribute.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the mass of the particle.
     */
    template<class T>
    double mass(const T & p)
    {
        double mass(0);
        if constexpr (std::is_same_v<T, caf::SRParticleTruthDLPProxy>)
        {
            mass = p.mass;
        }
        else
        {
            switch(int(pvars::pid(p)))
            {
                case pvars::kPhoton:
                    mass = 0;
                    break;
                case pvars::kElectron:
                    mass = ELECTRON_MASS;
                    break;
                case pvars::kMuon:
                    mass = MUON_MASS;
                    break;
                case pvars::kPion:
                    mass = PION_MASS;
                    break;
                case pvars::kProton:
                    mass = PROTON_MASS;
                    break;
                default:
                    mass = PLACEHOLDERVALUE;
                    break;
            }
        }
        return mass;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, mass, mass);

    /**
     * @brief Variable for the CSDA kinetic energy of the particle.
     * @details The CSDA kinetic energy is calculated upstream in the SPINE
     * reconstruction by relating the length of the track to the energy loss
     * of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the CSDA kinetic energy of the particle.
     * @note This function is only valid for particles which are contained in
     * the detector.
     */
    template<class T>
    double csda_ke(const T & p)
    {
        double pidx(pvars::pid(p));
        if(pidx < 0 || std::isinf(p.csda_ke_per_pid[pidx]))
            return PLACEHOLDERVALUE;
        return p.csda_ke_per_pid[pidx];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, csda_ke, csda_ke);

    /**
     * @brief Variable for the MCS kinetic energy of the particle.
     * @details The MCS kinetic energy is calculated upstream in the SPINE
     * reconstruction by comparing the distribution of successive angles of
     * track segments to the expected distribution for multiple scattering.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the MCS kinetic energy of the particle.
     */
    template<class T>
    double mcs_ke(const T & p)
    {
        size_t pidx(pvars::pid(p));
        return std::isinf(p.mcs_ke_per_pid[pidx]) ? PLACEHOLDERVALUE : (double)p.mcs_ke_per_pid[pidx];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, mcs_ke, mcs_ke);

    /**
     * @brief Default calorimetric KE: raw p.calo_ke field, default for calofn<RParticleType>.
     */
    template<class T>
    double default_calo_ke(const T & p)
    {
        if constexpr (std::is_same_v<T, caf::SRParticleTruthDLPProxy>)
            return p.ke;
        else
            return p.calo_ke;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, default_calo_ke, default_calo_ke);

    /**
     * @brief Runtime-switchable KE estimator, templated on particle type.
     * @details calofn<RParticleType> defaults to default_calo_ke; calofn<TParticleType>
     * defaults to default_true_ke. Both can be overridden via general.calofn_reco /
     * general.calofn_true in the configuration. Set alongside primfn/pidfn in main.cc.
     */
    template<class T>
    extern std::shared_ptr<VarFn<T>> calofn;

    /**
     * @brief Variable for the calorimetric kinetic energy of the particle.
     * @details Dispatches through calofn<T>, allowing runtime selection of the KE
     * estimator for both true and reconstructed particles.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the calorimetric kinetic energy of the particle.
     */
    template<class T>
    double calo_ke(const T & p)
    {
        return (*calofn<T>)(p);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, calo_ke, calo_ke);

    /**
     * @brief Variable for true particle starting kinetic energy.
     * @details The starting kinetic energy is defined as the total energy
     * minus the rest mass energy of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the starting kinetic energy of the particle.
     */
    template<class T>
    double ke(const T & p)
    {
        double energy(0);
        if constexpr (std::is_same_v<T, caf::SRParticleTruthDLPProxy>)
        {
            energy = p.energy_init - mass(p);
        }
        else
        {
            if(pvars::pid(p) < 2) [[likely]]
                energy += calo_ke(p);
            else
            {
                if(p.is_contained) energy += csda_ke(p);
                else energy += mcs_ke(p);
            }
        }
        return energy;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, ke, ke);

    /**
     * @brief Variable for the best estimate of the particle energy.
     * @details At the most basic decision level, this is based on the
     * shower/track designation. Showers can only be reconstructed
     * calorimetrically, while tracks can be reconstructed calorimetrically,
     * by range (if contained), or by multiple scattering (if exiting).
     * @tparam T the type of particle.
     * @param p the particle to apply the variable on.
     * @return the best estimate of the particle energy.
     */
    template<class T>
    double energy(const T & p)
    {
        double energy = ke(p) + mass(p);
        return energy;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, energy, energy);

    /**
     * @brief Variable for the difference between the mcs and csda kinetic
     * energies of the particle normalized by the csda kinetic energy.
     * @details This variable primarily exists to be used for studies of the
     * performance (and systematic coverage) of the MCS energy reconstruction
     * method without needing to save sensitive quantities. This variable is
     * calculated as the MCS kinetic energy minus the CSDA kinetic energy, so
     * it is expected to be near zero for well-behaved reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the difference between the MCS and CSDA kinetic energies of the
     * particle normalized by the CSDA kinetic energy.
     */
    template<class T>
    double mcs_csda_diff(const T & p)
    {
        return (mcs_ke(p) - csda_ke(p)) / csda_ke(p);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, mcs_csda_diff, mcs_csda_diff);

    /**
     * @brief Variable for the difference between the calorimetric and CSDA
     * kinetic energies of the particle normalized by the CSDA kinetic energy.
     * @details This variable primarily exists to be used for studies of the
     * performance (and systematic coverage) of the calorimetric energy
     * reconstruction method without needing to save sensitive quantities. This
     * variable is calculated as the calorimetric kinetic energy minus the CSDA
     * kinetic energy, so it is expected to be near zero for well-behaved
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the difference between the calorimetric and CSDA kinetic
     * energies of the particle normalized by the CSDA kinetic energy.
     */
    template<class T>
    double calo_csda_diff(const T & p)
    {
        return (calo_ke(p) - csda_ke(p)) / csda_ke(p);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, calo_csda_diff, calo_csda_diff);

    /**
     * @brief Variable for the length of the particle track.
     * @details The length of the track is calculated upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the length of the particle track.
     */
    template<class T>
    double length(const T & p)
    {
        return p.length;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, length, length);

    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * a horizontal anode plane.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of a horizontal anode plane (e.g. the front induction plane of ICARUS).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_horizontal(const T & p)
    {
        // Wire orientation
        double wx(0), wy(1), wz(0);
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_horizontal, theta_xw_horizontal);

    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * an anode plane with wires oriented along an angle +60 degrees from the
     * horizontal.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of an anode plane with wires oriented along an angle of +60 degrees from
     * the horizontal (e.g. the second induction / collection plane of ICARUS).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_p60(const T & p)
    {
        // Wire orientation
        double wx(0), wy(0.5 * std::sqrt(3)), wz(0.5);
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_p60, theta_xw_p60);
    
    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * an anode plane with wires oriented along an angle -60 degrees from the
     * horizontal.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of an anode plane with wires oriented along an angle of -60 degrees from
     * the horizontal (e.g. the third induction / collection plane of ICARUS).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_m60(const T & p)
    {
        // Wire orientation
        double wx(0), wy(-0.5 * std::sqrt(3)), wz(0.5);
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_m60, theta_xw_m60);
    
    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * a vertical anode plane.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of a vertical anode plane (e.g. the collection plane of SBND).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_vertical(const T & p)
    {
        // Wire orientation
        double wx(0), wy(1), wz(0);
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_vertical, theta_xw_vertical);

    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * an anode plane with wires oriented along an angle +30 degrees from the
     * horizontal.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of an anode plane with wires oriented along an angle of +30 degrees from
     * the horizontal (e.g. the first induction plane of SBND).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_p30(const T & p)
    {
        // Wire orientation
        double wx(0), wy(0.5), wz(0.5 * std::sqrt(3));
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_p30, theta_xw_p30);

    /**
     * @brief Variable for the angle of the particle in the x-wire plane for
     * an anode plane with wires oriented along an angle -30 degrees from the
     * horizontal.
     * @details The angle is calculated as the angle of the particle start
     * direction within the plane defined by the x-axis and the wire direction
     * of an anode plane with wires oriented along an angle of -30 degrees from
     * the horizontal (e.g. the second induction plane of SBND).
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the angle of the particle in the x-wire plane.
     */
    template<class T>
    double theta_xw_m30(const T & p)
    {
        // Wire orientation
        double wx(0), wy(-0.5), wz(0.5 * std::sqrt(3));
        return std::acos(p.start_dir[0] * wx + p.start_dir[1] * wy + p.start_dir[2] * wz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, theta_xw_m30, theta_xw_m30);

    /**
     * @brief Variable for the x-coordinate of the particle starting point.
     * @details The starting point is the point at which the particle is created
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-coordinate of the particle starting point.
     */
    template<class T>
    double start_x(const T & p)
    {
        return p.start_point[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_x, start_x);

    /**
     * @brief Variable for the x-coordinate of the particle starting position.
     * @details The starting position is the point at which the particle is
     * created and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-coordinate of the particle starting position.
     */
    template<class T>
    double start_position_x(const T & p)
    {
        return p.position[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, start_position_x, start_position_x);
    
    /**
     * @brief Variable for the y-coordinate of the particle starting point.
     * @details The starting point is the point at which the particle is created
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-coordinate of the particle starting point.
     */
    template<class T>
    double start_y(const T & p)
    {
        return p.start_point[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_y, start_y);

    /**
     * @brief Variable for the y-coordinate of the particle starting position.
     * @details The starting position is the point at which the particle is created
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-coordinate of the particle starting position.
     */
    template<class T>
    double start_position_y(const T & p)
    {
        return p.position[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, start_position_y, start_position_y);

    /**
     * @brief Variable for the z-coordinate of the particle starting point.
     * @details The starting point is the point at which the particle is created
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-coordinate of the particle starting point.
     */
    template<class T>
    double start_z(const T & p)
    {
        return p.start_point[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_z, start_z);

    /**
     * @brief Variable for the z-coordinate of the particle starting position.
     * @details The starting position is the point at which the particle is created
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-coordinate of the particle starting position.
     */
    template<class T>
    double start_position_z(const T & p)
    {
        return p.position[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, start_position_z, start_position_z);

    /**
     * @brief Variable for the x-coordinate of the particle end point.
     * @details The end point is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-coordinate of the particle end point.
     */
    template<class T>
    double end_x(const T & p)
    {
        return std::isinf(p.end_point[0]) ? PLACEHOLDERVALUE : (double)p.end_point[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_x, end_x);

    /**
     * @brief Variable for the x-coordinate of the particle end position.
     * @details The end position is the point at which the particle ends
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-coordinate of the particle end position.
     */
    template<class T>
    double end_position_x(const T & p)
    {
        return p.end_position[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, end_position_x, end_position_x);

    /**
     * @brief Variable for the y-coordinate of the particle end point.
     * @details The end point is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-coordinate of the particle end point.
     */
    template<class T>
    double end_y(const T & p)
    {
        return std::isinf(p.end_point[1]) ? PLACEHOLDERVALUE : (double)p.end_point[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_y, end_y);

    /**
     * @brief Variable for the y-coordinate of the particle end position.
     * @details The end position is the point at which the particle ends
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-coordinate of the particle end position.
     */
    template<class T>
    double end_position_y(const T & p)
    {
        return p.end_position[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, end_position_y, end_position_y);
    
    /**
     * @brief Variable for the z-coordinate of the particle end point.
     * @details The end point is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-coordinate of the particle end point.
     */
    template<class T>
    double end_z(const T & p)
    {
        return std::isinf(p.end_point[2]) ? PLACEHOLDERVALUE : (double)p.end_point[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_z, end_z);

    /**
     * @brief Variable for the z-coordinate of the particle end position.
     * @details The end position is the point at which the particle ends
     * and is predicted upstream in the SPINE reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-coordinate of the particle end position.
     */
    template<class T>
    double end_position_z(const T & p)
    {
        return p.end_position[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::TrueParticle, end_position_z, end_position_z);

    /**
     * @brief Variable for the x-component of the particle start direction.
     * @details The start direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-component of the particle start direction.
     */
    template<class T>
    double start_dir_x(const T & p)
    {
        return std::isinf(p.start_dir[0]) ? PLACEHOLDERVALUE : (double)p.start_dir[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_dir_x, start_dir_x);
    
    /**
     * @brief Variable for the y-component of the particle start direction.
     * @details The start direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-component of the particle start direction.
     */
    template<class T>
    double start_dir_y(const T & p)
    {
        return std::isinf(p.start_dir[1]) ? PLACEHOLDERVALUE : (double)p.start_dir[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_dir_y, start_dir_y);

    /**
     * @brief Variable for the z-component of the particle start direction.
     * @details The start direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-component of the particle start direction.
     */
    template<class T>
    double start_dir_z(const T & p)
    {
        return std::isinf(p.start_dir[2]) ? PLACEHOLDERVALUE : (double)p.start_dir[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, start_dir_z, start_dir_z);

    /**
     * @brief Variable for the x-component of the particle end direction.
     * @details The end direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-component of the particle end direction.
     */
    template<class T>
    double end_dir_x(const T & p)
    {
        return std::isinf(p.end_dir[0]) ? PLACEHOLDERVALUE : (double)p.end_dir[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_dir_x, end_dir_x);

    /**
     * @brief Variable for the y-component of the particle end direction.
     * @details The end direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the y-component of the particle end direction.
     */
    template<class T>
    double end_dir_y(const T & p)
    {
        return std::isinf(p.end_dir[1]) ? PLACEHOLDERVALUE : (double)p.end_dir[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_dir_y, end_dir_y);

    /**
     * @brief Variable for the z-component of the particle end direction.
     * @details The end direction is predicted upstream in the SPINE
     * reconstruction.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-component of the particle end direction.
     */
    template<class T>
    double end_dir_z(const T & p)
    {
        return std::isinf(p.end_dir[2]) ? PLACEHOLDERVALUE : (double)p.end_dir[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, end_dir_z, end_dir_z);

    /**
     * @brief Variable for the offset of the particle from the cathode.
     * @details The cathode offset represents the offset due to out-of-timeness
     * of the particle. A negative offset indicates that the particle's t0 is
     * before t=0.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the offset of the particle from the cathode.
     */
    template<class T>
    double cathode_offset(const T & p)
    {
        return (std::isinf(p.cathode_offset) ? PLACEHOLDERVALUE : (double)p.cathode_offset);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, cathode_offset, cathode_offset);

    /**
     * @brief Variable for the magnitude of the particle momentum.
     * @details The momentum is calculated upstream in the SPINE reconstruction
     * using the kinetic energy and mass of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the magnitude of the particle momentum.
     */
    template<class T>
    double p(const T & p)
    {
        return p.p;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, p, p);

    /**
     * @brief Variable for the x-component of the particle momentum.
     * @details The momentum is calculated upstream in the SPINE reconstruction
     * using the kinetic energy and mass of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-component of the particle momentum.
     */
    template<class T>
    double px(const T & p)
    {
        return p.momentum[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, px, px);
    
    /**
     * @brief Variable for the y-component of the particle momentum.
     * @details The momentum is calculated upstream in the SPINE reconstruction
     * using the kinetic energy and mass of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the x-component of the particle momentum.
     */
    template<class T>
    double py(const T & p)
    {
        return p.momentum[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, py, py);

    /**
     * @brief Variable for the z-component of the particle momentum.
     * @details The momentum is calculated upstream in the SPINE reconstruction
     * using the kinetic energy and mass of the particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the z-component of the particle momentum.
     */
    template<class T>
    double pz(const T & p)
    {
        return p.momentum[2];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, pz, pz);
    
    /**
     * @brief Variable for the transverse momentum of a particle.
     * @details This function calculates the transverse momentum of the
     * particle with respect to the assumed neutrino direction. The neutrino
     * direction is assumed to either be the BNB axis direction (z-axis) or the
     * unit vector pointing from the NuMI target to the interaction vertex.
     * See @ref utilities::transverse_momentum for details on the extraction of
     * the transverse momentum.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the transverse momentum of the particle.
     */
    template<class T>
    double dpT(const T & p)
    {
        utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
        utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
        utilities::three_vector pt = utilities::transverse_momentum(momentum, vtx);
        return utilities::magnitude(pt);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, dpT, dpT);

    /**
     * @brief Variable for the polar angle (w.r.t the z-axis) of the particle.
     * @details The polar angle is defined as the arccosine of the z-component
     * of the momentum vector. This variable is useful for identifying particles
     * which are produced transversely to the beam.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the polar angle of the particle.
     */
    template<class T>
    double polar_angle(const T & p)
    {
        return std::acos(p.start_dir[2]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, polar_angle, polar_angle);

    /**
     * @brief Variable for the azimuthal angle of the particle.
     * @details The azimuthal angle is defined as the arctangent of the y- and
     * x-components of the momentum vector. That is, the angle in the x-y plane
     * from the x-axis.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the azimuthal angle of the particle.
     */
    template<class T>
    double azimuthal_angle(const T & p)
    {
        return std::atan2(p.start_dir[1], p.start_dir[0]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, azimuthal_angle, azimuthal_angle);

    /**
     * @brief Variable for the azimuthal angle of the particle (Dent
     * convention).
     * @details The azimuthal angle is defined as the arctangent of the x-
     * and y-components of the momentum vector, measured from the y-axis
     * towards the x-axis. That is, phi = 0 points along +Y, phi = +90
     * degrees points along +X, phi = -90 degrees points along -X, and
     * phi = +-180 degrees points along -Y.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the azimuthal angle of the particle in the Dent convention.
     */
    template<class T>
    double azimuthal_angle_dent(const T & p)
    {
        return std::atan2(p.start_dir[0], p.start_dir[1]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::BothParticle, azimuthal_angle_dent, azimuthal_angle_dent);

    /**
     * @brief Variable for the start dE/dx of the particle.
     * @details The start dE/dx is calculated upstream in the SPINE
     * reconstruction using the segment of the track near the start point.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the start dE/dx of the particle.
     */
    template<class T>
    double start_dedx(const T & p)
    {
        return p.start_dedx;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, start_dedx, start_dedx);

    /**
     * @brief Variable for the "straightness" of the particle near the start.
     * @details The start straightness is calculated upstream in the SPINE as 
     * the principal explained variance ratio (PCA) of the 3D coordinates for
     * points within distance r from the start point.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the start straightness of the particle.
     */
    template<class T>
    double start_straightness(const T & p)
    {
        return std::isinf(p.start_straightness) ? PLACEHOLDERVALUE : (double)p.start_straightness;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, start_straightness, start_straightness);

    /**
     * @brief Variable for the "axial spread" of the particle.
     * @details The axial spread is calculated upstream in the SPINE as the 
     * measure of correlation between the transverse coordinate of each point
     * and the longitudinal coordinate along the particle axis.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the axial spread of the particle.
     */
    template<class T>
    double axial_spread(const T & p)
    {
        return std::isinf(p.axial_spread) ? PLACEHOLDERVALUE : (double)p.axial_spread;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, axial_spread, axial_spread);

    /**
     * @brief Variable for the "directional spread" of the particle.
     * @details The directional spread is calculated upstream in the SPINE as a
     * measure of the spread of unit vectors pointing from the start to each 
     * point in the particle. 
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the directional spread of the particle.
     */
    template<class T>
    double directional_spread(const T & p)
    {
        return std::isinf(p.directional_spread) ? PLACEHOLDERVALUE : (double)p.directional_spread;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, directional_spread, directional_spread);

    /**
     * @brief Variable for the distance of the particle start point from the
     * parent interaction vertex.
     * @details The vertex distance is calculated upstream in the SPINE as the
     * Euclidean distance between the start point of the particle and the 
     * interaction vertex. It is intended to be a handle on the shower
     * conversion distance and can be used to discriminate between electron
     * and photon induced showers.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the vertex distance of the particle.
     */
    template<class T>
    double vertex_distance(const T & p)
    {
        return std::isinf(p.vertex_distance) ? PLACEHOLDERVALUE : (double)p.vertex_distance;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, vertex_distance, vertex_distance);

    /**
     * @brief Variable for the photon softmax score of the particle.
     * @details The photon softmax score represents the confidence that the
     * network has in the particle being a photon. The score is between 0 and 1,
     * with 1 being the most confident that the particle is a photon.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the photon softmax score of the particle.
     */
    template<class T>
    double photon_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kPhoton];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, photon_softmax, photon_softmax);

    /**
     * @brief Variable for the electron softmax score of the particle.
     * @details The electron softmax score represents the confidence that the
     * network has in the particle being an electron. The score is between 0 and 1,
     * with 1 being the most confident that the particle is an electron.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the electron softmax score of the particle.
     */
    template<class T>
    double electron_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kElectron];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, electron_softmax, electron_softmax);
    
    /**
     * @brief Variable for the muon softmax score of the particle.
     * @details The muon softmax score represents the confidence that the
     * network has in the particle being a muon. The score is between 0 and 1,
     * with 1 being the most confident that the particle is a muon.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the muon softmax score of the particle.
     */
    template<class T>
    double muon_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kMuon];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, muon_softmax, muon_softmax);

    /**
     * @brief Variable for the pion softmax score of the particle.
     * @details The pion softmax score represents the confidence that the
     * network has in the particle being a pion. The score is between 0 and 1,
     * with 1 being the most confident that the particle is a pion.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the pion softmax score of the particle.
     */
    template<class T>
    double pion_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kPion];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, pion_softmax, pion_softmax);

    /**
     * @brief Variable for the proton softmax score of the particle.
     * @details The proton softmax score represents the confidence that the
     * network has in the particle being a proton. The score is between 0 and 1,
     * with 1 being the most confident that the particle is a proton.
     * @tparam p the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the proton softmax score of the particle.
     */
    template<class T>
    double proton_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kProton];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, proton_softmax, proton_softmax);

    /**
     * @brief Variable for the "MIP" softmax score of the particle.
     * @details The "MIP" softmax score is calculated as the sum of the softmax
     * scores for the muon and pion. The score represents the confidence that
     * the network has in the particle being a minimum ionizing particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the "MIP" softmax score of the particle.
     */
    template<class T>
    double mip_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kMuon] + p.pid_scores[pvars::kPion];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, mip_softmax, mip_softmax);

    /**
     * @brief Variable for the "hadron" softmax score of the particle.
     * @details The "hadron" softmax score is calculated as the sum of the softmax
     * scores for the pion and proton. The score represents the confidence that
     * the network has in the particle being a hadron.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the "hadron" softmax score of the particle.
     */
    template<class T>
    double hadron_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.pid_scores[pvars::kPion] + p.pid_scores[pvars::kProton];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, hadron_softmax, hadron_softmax);

    /**
     * @brief Variable for the primary softmax score of the particle.
     * @details The primary softmax score represents the confidence that the
     * network has in the particle being a primary particle. The score is between
     * 0 and 1, with 1 being the most confident that the particle is a primary
     * particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the primary softmax score of the particle.
     */
    template<class T>
    double primary_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.primary_scores[1];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, primary_softmax, primary_softmax);

    /**
     * @brief Variable for the secondary softmax score of the particle.
     * @details The secondary softmax score represents the confidence that the
     * network has in the particle being a secondary particle. The score is between
     * 0 and 1, with 1 being the most confident that the particle is a secondary
     * particle.
     * @tparam T the type of particle (true or reco).
     * @param p the particle to apply the variable on.
     * @return the secondary softmax score of the particle.
     */
    template<class T>
    double secondary_softmax(const caf::SRParticleDLPProxy & p)
    {
        return p.primary_scores[0];
    }
    REGISTER_VAR_SCOPE(RegistrationScope::RecoParticle, secondary_softmax, secondary_softmax);
}
#endif // PARTICLE_VARIABLES_H