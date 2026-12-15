// SPDX-FileCopyrightText: 2024-2026 Daniel Kitzmann
// SPDX-FileCopyrightText: 2026 Esther Wang
// SPDX-License-Identifier: GPL-3.0-or-later
//
// This file is part of BeAR (https://github.com/newstrangeworlds/BeAR).

#ifdef _SETUP_PY
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"
#include "pybind11/numpy.h"
#else
#include "../../_deps/pybind11-src/include/pybind11/pybind11.h"
#include "../../_deps/pybind11-src/include/pybind11/stl.h"
#include "../../_deps/pybind11-src/include/pybind11/numpy.h"
#endif

#include "../../src/config/global_config.h"
#include "../../src/spectral_grid/spectral_grid.h"
#include "../../src/retrieval/retrieval.h"
#include "../../../src/retrieval/priors.h"
#include "../../src/retrieval/post_process.h"
#include "../../src/observations/observations.h"
#include "../../src/forward_model/forward_model.h"
#include "../../../src/forward_model/generic_config.h"
#include "../../src/forward_model/transmission/transmission.h"
#include "../../src/forward_model/secondary_eclipse/secondary_eclipse.h"
#include "../../src/forward_model/secondary_eclipse_bb/secondary_eclipse_bb.h"
#include "../../src/forward_model/flat_line/flat_line.h"
#include "../../src/forward_model/emission/emission.h"


namespace py = pybind11;

PYBIND11_MODULE(bear, m) {
    py::class_<bear::GlobalConfig>(m, "Config")
        .def(py::init<>())
        .def(py::init<const std::string>())
        .def(py::init<
            const bool,
            const std::string,
            const std::string,
            const std::string,
            const double,
            const std::string,
            const std::string>())
        .def("loadConfigFile", &bear::GlobalConfig::loadConfigFile)
        .def_readwrite("forward_model_type", &bear::GlobalConfig::forward_model_type)
        .def_readwrite("retrieval_folder_path", &bear::GlobalConfig::retrieval_folder_path)
        .def_readwrite("output_path", &bear::GlobalConfig::output_path)
        .def_readwrite("post_output_path", &bear::GlobalConfig::post_output_path)
        .def_readwrite("wavenumber_file_path", &bear::GlobalConfig::wavenumber_file_path)
        .def_readwrite("cross_section_file_path", &bear::GlobalConfig::cross_section_file_path)
        .def_readwrite("spectral_disecretisation", &bear::GlobalConfig::spectral_disecretisation)
        .def_readwrite("spectral_resolution", &bear::GlobalConfig::spectral_resolution)
        .def_readwrite("use_error_inflation", &bear::GlobalConfig::use_error_inflation)
        .def_readwrite("use_gpu", &bear::GlobalConfig::use_gpu)
        .def_readwrite("nb_omp_processes", &bear::GlobalConfig::nb_omp_processes);

    py::class_<bear::ObservationInput>(m, "Observation")
        .def(py::init<>())
        .def(py::init<std::string, std::string>())
        .def(py::init<
          std::string, 
          std::string, 
          const std::vector<double>& ,
          const std::vector<double>& ,
          const std::vector<double>&>())
        .def(py::init<
          std::string, 
          std::string, 
          const std::vector<std::vector<double>>& ,
          const std::vector<double>& ,
          const std::vector<double>&>())
        .def_readwrite("name", &bear::ObservationInput::name)
        .def_readwrite("type", &bear::ObservationInput::type)
        .def_readwrite("wavelengths", &bear::ObservationInput::wavelengths)
        .def_readwrite("bin_wavelength_edges", &bear::ObservationInput::bin_wavelength_edges)
        .def_readwrite("data", &bear::ObservationInput::data)
        .def_readwrite("data_error", &bear::ObservationInput::data_error)
        .def_readwrite("likelihood_weight", &bear::ObservationInput::likelihood_weight)
        .def_readwrite("instrument_profile_fwhm", &bear::ObservationInput::instrument_profile_fwhm)
        .def_readwrite("filter_response", &bear::ObservationInput::filter_response)
        .def_readwrite("filter_detector_type", &bear::ObservationInput::filter_detector_type)
        .def_readwrite("spectrum_modifier_id", &bear::ObservationInput::spectrum_modifier_id);

    py::class_<bear::PriorConfig>(m, "Prior")
        .def(py::init<
           std::string, 
           std::string, 
           std::vector<double>>())
        .def(py::init<
           std::string, 
           std::string, 
           std::vector<double>,
           std::string>())
        .def_readwrite("type", &bear::PriorConfig::type)
        .def_readwrite("description", &bear::PriorConfig::description)
        .def_readwrite("parameter", &bear::PriorConfig::parameter)
        .def_readwrite("unit", &bear::PriorConfig::unit)
        .def_readwrite("link_target", &bear::PriorConfig::link_target);

    py::class_<bear::ForwardModelOutput>(m, "ForwardModelOutput")
        .def(py::init<>())
        .def_readwrite("neglect_model", &bear::ForwardModelOutput::neglect_model)
        .def_readwrite("spectrum", &bear::ForwardModelOutput::spectrum)
        .def_readwrite("spectrum_obs", &bear::ForwardModelOutput::spectrum_obs);

    py::class_<bear::AtmosphereOutput>(m, "AtmosphereOutput")
        .def(py::init<>())
        .def_readwrite("neglect_model", &bear::AtmosphereOutput::neglect_model)
        .def_readwrite("pressure", &bear::AtmosphereOutput::pressure)
        .def_readwrite("altitude", &bear::AtmosphereOutput::altitude)
        .def_readwrite("temperature", &bear::AtmosphereOutput::temperature)
        .def_readwrite("species_symbols", &bear::AtmosphereOutput::species_symbols)
        .def_readwrite("mixing_ratios", &bear::AtmosphereOutput::mixing_ratios);

    py::class_<bear::HighResLayout>(m, "HighResLayout")
        .def(py::init<>())
        .def_readonly("valid", &bear::HighResLayout::valid)
        .def_readonly("nb_orders", &bear::HighResLayout::nb_orders)
        .def_readonly("nb_exposures", &bear::HighResLayout::nb_exposures)
        .def_readonly("kp_ref", &bear::HighResLayout::kp_ref)
        .def_readonly("vsys_ref", &bear::HighResLayout::vsys_ref)
        .def_readonly("order_nb_pixels", &bear::HighResLayout::order_nb_pixels)
        .def_readonly("orbital_phases", &bear::HighResLayout::orbital_phases)
        .def_readonly("wavelengths", &bear::HighResLayout::wavelengths)
        .def_property_readonly("data_filtered",
          [](const bear::HighResLayout& s) {
            return py::array_t<float>(s.data_filtered.size(),
                                      s.data_filtered.data());
          });

    py::class_<bear::HighResModelExport>(m, "HighResModelExport")
        .def(py::init<>())
        .def_readonly("valid", &bear::HighResModelExport::valid)
        .def_readonly("nb_exposures", &bear::HighResModelExport::nb_exposures)
        .def_readonly("nb_pixels", &bear::HighResModelExport::nb_pixels)
        .def_readonly("wavelengths", &bear::HighResModelExport::wavelengths)
        .def_readonly("model_unfiltered", &bear::HighResModelExport::model_unfiltered)
        .def_readonly("model_filtered", &bear::HighResModelExport::model_filtered)
        .def_readonly("data_filtered", &bear::HighResModelExport::data_filtered);

    py::class_<bear::Retrieval>(m, "Retrieval")
        .def(py::init<
          bear::GlobalConfig*>(), py::keep_alive<1, 2>())
        .def(py::init<
          bear::GlobalConfig*,
          bear::GenericConfig*,
          const std::vector<bear::ObservationInput>&,
          const std::vector<bear::PriorConfig>&>())
        .def_readwrite("spectral_grid", &bear::Retrieval::spectral_grid)
        .def("nbParameters", &bear::Retrieval::nbParameters)
        .def("convertCubeParameters", [](bear::Retrieval& self, std::vector<double> cube) {
            auto result = self.convertCubeParameters(cube);
            const size_t n_total = self.priors.number();
            const size_t n_free  = self.priors.numberFree();
            std::vector<double> free_params(n_free), free_phys(n_free);
            for (size_t i = 0; i < n_total; i++) {
                int j = self.priors.free_cube_index[i];
                if (j >= 0) {
                    free_params[j] = result.first[i];
                    free_phys[j]   = result.second[i];
                }
            }
            return std::make_pair(free_params, free_phys);
        })
        .def("convertToPhysicalParameters", &bear::Retrieval::convertToPhysicalParameters)
        .def("convertToParameterUnits", &bear::Retrieval::convertToParameterUnits)
        .def("computeLikelihood", [](bear::Retrieval& self, std::vector<double> free_phys) {
            auto full = self.priors.expandFreeToFull(free_phys);
            return self.computeLikelihood(full);
        })
        .def("computeModel", &bear::Retrieval::computeModel)
        .def("computeHighResModelFlat",
          [](bear::Retrieval& self, std::vector<double> free_phys,
             const size_t obs_index, const bool apply_projection) {
            auto full = self.priors.expandFreeToFull(free_phys);
            auto v = self.computeHighResModelFlat(full, obs_index,
                                                  apply_projection);
            return py::array_t<float>(v.size(), v.data());
          },
          py::arg("parameters"), py::arg("observation_index") = 0,
          py::arg("apply_projection") = true)
        .def("highResLayout", &bear::Retrieval::highResLayout,
          py::arg("observation_index") = 0)
        .def("computeHighResModelMatrices",
          [](bear::Retrieval& self, std::vector<double> free_phys,
             const size_t obs_index, const size_t order_index) {
            auto full = self.priors.expandFreeToFull(free_phys);
            return self.computeHighResModelMatrices(full, obs_index, order_index);
          },
          py::arg("parameters"), py::arg("observation_index") = 0,
          py::arg("order_index") = 0)
        .def("computeAtmosphereStructure", &bear::PostProcess::computeAtmosphereStructure);

    py::class_<bear::PostProcess>(m, "PostProcess")
        .def(py::init<bear::GlobalConfig*>(), py::keep_alive<1, 2>())
        .def(py::init<
          bear::GlobalConfig*,
          bear::GenericConfig*,
          bear::GenericConfig*,
          const std::vector<bear::ObservationInput>&,
          const std::vector<bear::PriorConfig>&>())
        .def_readwrite("spectral_grid", &bear::PostProcess::spectral_grid)
        .def("convertToPhysicalParameters", &bear::PostProcess::convertToPhysicalParameters)
        .def("convertToParameterUnits", &bear::PostProcess::convertToParameterUnits)
        .def("computeModel", &bear::PostProcess::computeModel)
        .def("computeAtmosphereStructure", &bear::PostProcess::computeAtmosphereStructure)
        .def("run", static_cast<bool (bear::PostProcess::*)()>(&bear::PostProcess::run))
        .def("run", static_cast<bool (bear::PostProcess::*)(
            const std::string)>(&bear::PostProcess::run))
        .def("run", static_cast<bool (bear::PostProcess::*)(
            std::vector<std::vector<double>>&, 
            std::vector<double>&)>(&bear::PostProcess::run));

    //the models keep raw pointers to the config and the spectral grid, so those
    //Python objects must outlive them (keep_alive ties their lifetime to the model)
    py::class_<bear::SpectralGrid>(m, "SpectralGrid")
        .def(py::init<bear::GlobalConfig*>(), py::keep_alive<1, 2>())
        .def(py::init<bear::GlobalConfig*, double, double>(), py::keep_alive<1, 2>())
        .def_readwrite("wavenumber_list", &bear::SpectralGrid::wavenumber_list)
        .def_readwrite("wavelength_list", &bear::SpectralGrid::wavelength_list)
        .def("wavelengthToWavenumber", static_cast<double (bear::SpectralGrid::*)(const double)>(&bear::SpectralGrid::wavelengthToWavenumber));
    
    py::class_<bear::GenericConfig> genericConfig(m, "GenericConfig");

    py::class_<bear::TransmissionModelConfig>(m, "TransmissionModelConfig", genericConfig)
        .def(py::init<const std::string&>())
        .def(py::init<
          const int,
          const double,
          const double,
          const std::string&,
          const std::vector<std::string>& ,
          const std::vector<std::string>& ,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&>())
        .def(py::init<
          const bool, 
          const bool, 
          const bool,
          const int,
          const double,
          const double,
          const std::string&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&>())
        .def_readwrite("transmission_backend", &bear::TransmissionModelConfig::transmission_backend)
        .def_readwrite("nb_grid_points", &bear::TransmissionModelConfig::nb_grid_points)
        .def_readwrite("atmos_boundaries", &bear::TransmissionModelConfig::atmos_boundaries)
        .def_readwrite("reference_pressure", &bear::TransmissionModelConfig::reference_pressure)
        .def_readwrite("fit_mean_molecular_weight", &bear::TransmissionModelConfig::fit_mean_molecular_weight)
        .def_readwrite("fit_scale_height", &bear::TransmissionModelConfig::fit_scale_height)
        .def_readwrite("temperature_profile_model", &bear::TransmissionModelConfig::temperature_profile_model)
        .def_readwrite("temperature_profile_parameters", &bear::TransmissionModelConfig::temperature_profile_parameters)
        .def_readwrite("chemistry_model", &bear::TransmissionModelConfig::chemistry_model)
        .def_readwrite("chemistry_parameters", &bear::TransmissionModelConfig::chemistry_parameters)
        .def_readwrite("cloud_model", &bear::TransmissionModelConfig::cloud_model)
        .def_readwrite("cloud_model_parameters", &bear::TransmissionModelConfig::cloud_model_parameters)
        .def_readwrite("modules", &bear::TransmissionModelConfig::modules)
        .def_readwrite("modules_parameters", &bear::TransmissionModelConfig::modules_parameters)
        .def_readwrite("opacity_species_symbol", &bear::TransmissionModelConfig::opacity_species_symbol)
        .def_readwrite("opacity_species_folder", &bear::TransmissionModelConfig::opacity_species_folder);

    py::class_<bear::OccultationConfig>(m, "OccultationConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const int,
          const double,
          const double,
          const std::string,
          const std::vector<std::string>&,
          const std::string,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::string,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&>())
        .def_readwrite("nb_grid_points", &bear::OccultationConfig::nb_grid_points)
        .def_readwrite("atmos_boundaries", &bear::OccultationConfig::atmos_boundaries)
        .def_readwrite("temperature_profile_model", &bear::OccultationConfig::temperature_profile_model)
        .def_readwrite("temperature_profile_parameters", &bear::OccultationConfig::temperature_profile_parameters)
        .def_readwrite("radiative_transfer_model", &bear::OccultationConfig::radiative_transfer_model)
        .def_readwrite("radiative_transfer_parameters", &bear::OccultationConfig::radiative_transfer_parameters)
        .def_readwrite("stellar_spectrum_model", &bear::OccultationConfig::stellar_spectrum_model)
        .def_readwrite("stellar_model_parameters", &bear::OccultationConfig::stellar_model_parameters)
        .def_readwrite("chemistry_model", &bear::OccultationConfig::chemistry_model)
        .def_readwrite("chemistry_parameters", &bear::OccultationConfig::chemistry_parameters)
        .def_readwrite("cloud_model", &bear::OccultationConfig::cloud_model)
        .def_readwrite("cloud_model_parameters", &bear::OccultationConfig::cloud_model_parameters)
        .def_readwrite("opacity_species_symbol", &bear::OccultationConfig::opacity_species_symbol)
        .def_readwrite("opacity_species_folder", &bear::OccultationConfig::opacity_species_folder);

    py::class_<bear::OccultationBlackBodyConfig>(m, "OccultationBlackBodyConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const std::string,
          const std::vector<std::string>&>())
        .def_readwrite("stellar_spectrum_model", &bear::OccultationBlackBodyConfig::stellar_spectrum_model)
        .def_readwrite("stellar_model_parameters", &bear::OccultationBlackBodyConfig::stellar_model_parameters);

    py::class_<bear::EmissionModelConfig>(m, "EmissionModelConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const int,
          const double,
          const double,
          const std::string,
          const std::vector<std::string>&,
          const std::string,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&>())
        .def(py::init<
          const int,
          const double,
          const double,
          const std::string,
          const std::vector<std::string>&,
          const std::string,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::string>&,
          const std::vector<std::vector<std::string>>&>())
        .def_readwrite("nb_grid_points", &bear::EmissionModelConfig::nb_grid_points)
        .def_readwrite("atmos_boundaries", &bear::EmissionModelConfig::atmos_boundaries)
        .def_readwrite("temperature_profile_model", &bear::EmissionModelConfig::temperature_profile_model)
        .def_readwrite("temperature_profile_parameters", &bear::EmissionModelConfig::temperature_profile_parameters)
        .def_readwrite("radiative_transfer_model", &bear::EmissionModelConfig::radiative_transfer_model)
        .def_readwrite("radiative_transfer_parameters", &bear::EmissionModelConfig::radiative_transfer_parameters)
        .def_readwrite("chemistry_model", &bear::EmissionModelConfig::chemistry_model)
        .def_readwrite("chemistry_parameters", &bear::EmissionModelConfig::chemistry_parameters)
        .def_readwrite("cloud_model", &bear::EmissionModelConfig::cloud_model)
        .def_readwrite("cloud_model_parameters", &bear::EmissionModelConfig::cloud_model_parameters)
        .def_readwrite("opacity_species_symbol", &bear::EmissionModelConfig::opacity_species_symbol)
        .def_readwrite("opacity_species_folder", &bear::EmissionModelConfig::opacity_species_folder);

    py::class_<bear::TransmissionPostProcessConfig>(m, "TransmissionPostProcessConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const bool, 
          const bool, 
          const std::vector<std::string>&>())
        .def_readwrite("save_temperatures", &bear::TransmissionPostProcessConfig::save_temperatures)
        .def_readwrite("save_spectra", &bear::TransmissionPostProcessConfig::save_spectra)
        .def_readwrite("delete_sampler_files", &bear::TransmissionPostProcessConfig::delete_sampler_files);

    py::class_<bear::OccultationPostProcessConfig>(m, "OccultationPostProcessConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const bool, 
          const bool, 
          const bool,
          const std::vector<std::string>&>())
        .def_readwrite("save_temperatures", &bear::OccultationPostProcessConfig::save_temperatures)
        .def_readwrite("save_spectra", &bear::OccultationPostProcessConfig::save_spectra)
        .def_readwrite("save_contribution_functions", &bear::OccultationPostProcessConfig::save_contribution_functions)
        .def_readwrite("delete_sampler_files", &bear::OccultationPostProcessConfig::delete_sampler_files);

    py::class_<bear::EmissionPostProcessConfig>(m, "EmissionPostProcessConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const bool, 
          const bool,
          const bool, 
          const bool,
          const std::vector<std::string>&>())
        .def_readwrite("save_temperatures", &bear::EmissionPostProcessConfig::save_temperatures)
        .def_readwrite("save_effective_temperatures", &bear::EmissionPostProcessConfig::save_effective_temperatures)
        .def_readwrite("save_spectra", &bear::EmissionPostProcessConfig::save_spectra)
        .def_readwrite("save_contribution_functions", &bear::EmissionPostProcessConfig::save_contribution_functions)
        .def_readwrite("delete_sampler_files", &bear::EmissionPostProcessConfig::delete_sampler_files);

    py::class_<bear::OccultationBlackBodyPostConfig>(m, "OccultationBlackBodyPostConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const bool>())
        .def_readwrite("save_spectra", &bear::OccultationBlackBodyPostConfig::save_spectra)
        .def_readwrite("delete_sampler_files", &bear::OccultationBlackBodyPostConfig::delete_sampler_files);

    py::class_<bear::FlatLinePostProcessConfig>(m, "FlatLinePostProcessConfig", genericConfig)
        .def(py::init<
          const std::string&>())
        .def(py::init<
          const bool>())
        .def_readwrite("save_spectra", &bear::FlatLinePostProcessConfig::save_spectra)
        .def_readwrite("delete_sampler_files", &bear::FlatLinePostProcessConfig::delete_sampler_files);

    py::class_<bear::TransmissionModel>(m, "TransmissionModel")
        .def(py::init<
          bear::GlobalConfig*, 
          bear::SpectralGrid*, 
          const size_t, 
          const std::vector<std::string>&, 
          const std::vector<std::string>&>(), py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
        .def("calcSpectrum", &bear::TransmissionModel::calcSpectrum,
          py::arg("surface_gravity"),
          py::arg("planet_radius"),
          py::arg("radius_ratio"),
          py::arg("pressure"),
          py::arg("temperature"),
          py::arg("species_symbol"),
          py::arg("mixing_ratios"),
          py::arg("cloud_optical_depth"),
          py::arg("use_variable_gravity"),
          py::arg("reference_pressure") = 0.0);

    py::class_<bear::OccultationModel>(m, "OccultationModel")
        .def(py::init<
          bear::GlobalConfig*, 
          bear::SpectralGrid*, 
          const size_t, 
          const std::vector<double>&, 
          const std::vector<double>&, 
          const std::vector<std::string>&, 
          const std::vector<std::string>&>(), py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
        .def("calcSpectrum", &bear::OccultationModel::calcSpectrum);

    py::class_<bear::EmissionModel>(m, "EmissionModel")
        .def(py::init<
          bear::GlobalConfig*, 
          bear::SpectralGrid*, 
          const size_t, 
          const std::string,
          const std::vector<std::string>&,
          const std::vector<std::string>&, 
          const std::vector<std::string>&>(), py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
        .def("calcSpectrum", py::overload_cast<
          const double, const double, const double,
          const std::vector<double>&, const std::vector<double>&,
          const std::vector<std::string>&, const std::vector<std::vector<double>>&,
          const std::vector<std::vector<double>>&, const bool>(
            &bear::EmissionModel::calcSpectrum))
        .def("calcSpectrum", py::overload_cast<
          const double, const double, const double,
          const std::vector<double>&, const std::vector<double>&,
          const std::vector<std::string>&, const std::vector<std::vector<double>>&,
          const std::vector<std::vector<double>>&, const std::vector<std::vector<double>>&,
          const std::vector<std::vector<double>>&, const bool>(
            &bear::EmissionModel::calcSpectrum));
}
