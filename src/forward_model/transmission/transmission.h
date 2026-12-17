// SPDX-FileCopyrightText: 2024-2026 Daniel Kitzmann
// SPDX-License-Identifier: GPL-3.0-or-later
//
// This file is part of BeAR (https://github.com/newstrangeworlds/BeAR).

#ifndef _transmission_h
#define _transmission_h


#include <vector>
#include <iostream>
#include <cmath>
#include <fstream>
#include <string>
#include <memory>

#include "../forward_model.h"
#include "../generic_config.h"

#include "../../config/global_config.h"
#include "../../spectral_grid/spectral_grid.h"
#include "../../observations/observations.h"
#include "../atmosphere/atmosphere.h"
#include "../../cloud_model/cloud_model.h"
#include "../../chemistry/chemistry.h"
#include "../../temperature/temperature.h"
#include "../../transport_coeff/transport_coeff.h"
#include "../../transport_coeff/opacity_calc.h"
#include "../modules/module.h"
#include "../../chemistry/chem_species.h"


namespace bear {


constexpr double transmission_optical_depth_cutoff = 10;
constexpr double transmission_cutoff = 4.5399929e-5; //exp(-tau)


//this struct handles the Transmission Spectrum config
//it will read in the corresponding parameter file
//and will then be used to create a model object
class TransmissionModelConfig : public GenericConfig{
  public:
    std::string transmission_backend = "stock";
    size_t nb_grid_points = 0;

    std::vector<double> atmos_boundaries = {0, 0};

    bool fit_mean_molecular_weight = false;
    bool fit_scale_height = false;
    bool use_variable_gravity = true;

    //pressure in bar where the planet radius and the surface gravity are defined
    //for values <= 0, the bottom of the atmosphere is used
    double reference_pressure = 0.0;

    //bool use_optional_modules = false;

    std::string temperature_profile_model;
    std::vector<std::string> temperature_profile_parameters;

    std::vector<std::string> chemistry_model;
    std::vector<std::vector<std::string>> chemistry_parameters;

    std::vector<std::string> cloud_model;
    std::vector<std::vector<std::string>> cloud_model_parameters;

    std::vector<std::string> modules;
    std::vector<std::vector<std::string>> modules_parameters;

    std::vector<std::string> opacity_species_symbol;
    std::vector<std::string> opacity_species_folder;
    
    TransmissionModelConfig (
      const std::string& folder_path,
      const std::string& file_name = "forward_model.toml");
    TransmissionModelConfig (
      const int nb_grid_points_,
      const double atmos_bottom_pressure_,
      const double atmos_top_pressure_,
      const std::string& temperature_profile_model_,
      const std::vector<std::string>& temperature_profile_parameters_,
      const std::vector<std::string>& chemistry_model_,
      const std::vector<std::vector<std::string>>& chemistry_parameters_,
      const std::vector<std::string>& opacity_species_symbol_,
      const std::vector<std::string>& opacity_species_folder_);
    TransmissionModelConfig (
      const bool fit_mean_molecular_weight_, 
      const bool fit_scale_height_, 
      const bool use_variable_gravity_,
      const int nb_grid_points_,
      const double atmos_bottom_pressure_,
      const double atmos_top_pressure_,
      const std::string& temperature_profile_model_,
      const std::vector<std::string>& temperature_profile_parameters_,
      const std::vector<std::string>& chemistry_model_,
      const std::vector<std::vector<std::string>>& chemistry_parameters_,
      const std::vector<std::string>& opacity_species_symbol_,
      const std::vector<std::string>& opacity_species_folder_,
      const std::vector<std::string>& cloud_model_,
      const std::vector<std::vector<std::string>>& cloud_model_parameters_,
      const std::vector<std::string>& modules_,
      const std::vector<std::vector<std::string>>& modules_parameters_);
    virtual void readConfigFile(const std::string& file_name);
};


class TransmissionPostProcessConfig : public GenericConfig{
  public:
    bool save_temperatures = false;
    bool save_spectra = true;
    bool delete_sampler_files = false;
    std::vector<chemical_species_id> species_to_save;
    
    TransmissionPostProcessConfig (
      const std::string& folder_path,
      const std::string& file_name = "post_process.toml");
    TransmissionPostProcessConfig (
      const bool save_temperatures_, 
      const bool save_spectra_, 
      const std::vector<std::string>& species_to_save_);
    void readConfigFile(const std::string& file_name);
};



class TransmissionModel : public ForwardModel{
  public:
    TransmissionModel (
      const TransmissionModelConfig model_config,
      GlobalConfig* config_, 
      SpectralGrid* spectral_grid_,
      std::vector<Observation>& observations_);
    TransmissionModel (
      GlobalConfig* config_, 
      SpectralGrid* spectral_grid_,
      const size_t nb_grid_points_,
      const std::vector<std::string>& opacity_species_symbol,
      const std::vector<std::string>& opacity_species_folder);
    
    virtual ~TransmissionModel() override;

    virtual size_t parametersNumber() {
      return parameter_names.empty() ? nb_total_param() : parameter_names.size();};

    virtual bool calcModelCPU(
      const std::vector<double>& parameters, 
      std::vector<double>& spectrum, 
      std::vector<std::vector<double>>& spectrum_obs);
    
    virtual bool calcModelGPU(
      const std::vector<double>& parameter,
      float* spectrum,
      std::vector<float*>& spectrum_obs);
    
    virtual void postProcess(
      const std::vector< std::vector<double> >& model_parameter,
      const size_t best_fit_model,
      bool& delete_unused_files);

    virtual void postProcess(
      GenericConfig* post_process_config_,
      const std::vector< std::vector<double> >& model_parameter,
      const size_t best_fit_model,
      bool& delete_unused_files);

    virtual AtmosphereOutput getAtmosphereStructure(
      const std::vector<double>& physical_parameter,
      const std::vector<std::string>& species_symbols);
    
    virtual bool testModel(
      const std::vector<double>& parameters);

    std::vector<double> calcSpectrum(
      const double surface_gravity,
      const double planet_radius,
      const double radius_ratio,
      const std::vector<double>& pressure,
      const std::vector<double>& temperature,
      const std::vector<std::string>& species_symbol,
      const std::vector<std::vector<double>>& mixing_ratios,
      const std::vector<std::vector<double>>& cloud_optical_depth,
      const double use_variable_gravity,
      const double reference_pressure = 0.0);

    virtual void setHighResGrid(SpectralGrid* grid) override;

  protected:
    enum class Backend {stock, fp64, split_tf32};
    Backend backend = Backend::stock;
    bool calcModelGPUForOutput(
      const std::vector<double>& parameters, float* spectrum,
      std::vector<float*>& bands, double& offset) override;
    bool calcModelGPUImpl(
      const std::vector<double>& parameters, float* spectrum,
      std::vector<float*>& bands, double* offset);
    void checkTensorDevice();
    void calcTensorSpectrum(
      float* spectrum, size_t count, const float* absorption, const float* scattering,
      const float* cloud_depth, double radius, double star_radius, bool residual);
    double* tensor_altitudes_dev = nullptr;
    bool plain_bands = false;

    Atmosphere atmosphere;
    OpacityCalculation opacity_calc;
    std::unique_ptr<OpacityCalculation> opacity_calc_highres;

    std::unique_ptr<Temperature> temperature_profile;
    std::vector<std::unique_ptr<Chemistry>> chemistry;
    std::vector<std::unique_ptr<CloudModel>> cloud_models;
    std::vector<std::unique_ptr<Module>> modules;

    std::vector<std::string> opacity_species_symbol_;
    std::vector<std::string> opacity_species_folder_;

    // Module routing: indices into the modules vector
    std::vector<size_t> modules_lowres_idx;
    std::vector<size_t> modules_highres_idx;

    size_t nb_general_param = 0;
    size_t nb_total_chemistry_param = 0;
    size_t nb_temperature_param = 0;
    size_t nb_total_cloud_param = 0;
    size_t nb_total_modules_param = 0;

    size_t nb_total_param() {
        return nb_general_param 
          + nb_total_chemistry_param 
          + nb_temperature_param 
          + nb_total_cloud_param
          + nb_total_modules_param
          + nb_spectrum_modifier_param;};
    
    size_t nb_grid_points = 0;

    std::vector<std::vector<double>> cloud_extinction;
    float* model_spectrum_gpu_ = nullptr;      //spectrum buffer of calcSpectrum
    float* transmission_path_dev = nullptr;    //limb path lengths per (tangent height, layer)
    size_t transmission_path_size = 0;

    bool fit_mean_molecular_weight = false;
    bool fit_scale_height = false;
    bool use_variable_gravity = true;
    
    void initModules(
      const TransmissionModelConfig& model_config);
    
    std::vector<double> model_parameters;
    std::vector<double> chemistry_parameters;
    std::vector<double> cloud_parameters;
    std::vector<double> temperature_parameters;
    std::vector<double> module_parameters;
    std::vector<double> spectrum_modifier_parameters;
    
    void extractParameters(
      const std::vector<double>& parameters);
    
    bool calcAtmosphereStructure(
      const std::vector<double>& parameter);
    void setCloudProperties(
      const std::vector<std::vector<double>>& cloud_optical_depth);

    void postProcess(
      const TransmissionPostProcessConfig& post_process_config,
      const std::vector< std::vector<double> >& model_parameter,
      const size_t best_fit_model);

    void postProcessModel(
      const std::vector<double>& parameters, 
      std::vector<double>& temperature_profile, 
      std::vector<std::vector<double>>& mixing_ratios);

    void savePostProcessChemistry(
      const std::vector<std::vector<std::vector<double>>>& mixing_ratios, 
      const unsigned int species);
    void savePostProcessTemperatures(
      const std::vector<std::vector<double>>& temperature_profiles);
    
    void calcTransitDepthGPU(
      float* transit_radius_dev,
      float* absorption_coeff_dev,
      float* scattering_coeff_dev,
      float* cloud_optical_depth_dev,
      const Atmosphere& atmosphere,
      const size_t nb_spectral_points,
      const double radius_planet,
      const double radius_star,
      bool residual = false);

    void calcTransmissionSpectrum(
      const double bottom_radius,
      const double star_radius,
      std::vector<double>& spectrum);
    void calcTransmissionSpectrum(
      const double bottom_radius,
      const double star_radius,
      OpacityCalculation& opacity,
      const size_t nb_spectral_pts,
      std::vector<double>& spectrum);
    double calcTransitRadius(
      const unsigned int wavelength, 
      const double bottom_radius);
    double integrateEffectiveTangentHeight(
      const unsigned int wavelength, 
      const double bottom_radius);
    std::vector<double> tangentPathsTransmission(
      const unsigned int wavelength, 
      const double bottom_radius);
    double tangentOpticalDepth(
      const unsigned int tangent_altitude, 
      const unsigned int wavelength, 
      const double bottom_radius);
    double distanceToTangentCenter(
      const unsigned int tangent_altitude, 
      const unsigned int altitude, 
      const double bottom_radius);
};


}


#endif

