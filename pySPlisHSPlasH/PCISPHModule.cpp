//
// Created by sjeske on 1/28/20.
//
#include "common.h"

#include <SPlisHSPlasH/Pressure/PCISPH/SimulationDataPCISPH.h>
#include <SPlisHSPlasH/Pressure/PCISPH/TimeStepPCISPH.h>

#include <pybind11/pybind11.h>

namespace py = pybind11;

void PCISPHModule(py::module m_sub) {
    // ---------------------------------------
    // Class Simulation Data PCISPH
    // ---------------------------------------
    py::class_<SPH::SimulationDataPCISPH>(m_sub, "SimulationDataPCISPH")
            .def(py::init<>())
            .def("init", &SPH::SimulationDataPCISPH::init)
            .def("cleanup", &SPH::SimulationDataPCISPH::cleanup)
            .def("reset", &SPH::SimulationDataPCISPH::reset)
            .def("performNeighborhoodSearchSort", &SPH::SimulationDataPCISPH::performNeighborhoodSearchSort)
            .def("getPCISPH_ScalingFactor", &SPH::SimulationDataPCISPH::getPCISPH_ScalingFactor)
            .def("emittedParticles", &SPH::SimulationDataPCISPH::emittedParticles)

            .def("getPredictedPosition", (const Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int)const)(&SPH::SimulationDataPCISPH::getPredictedPosition))
            // .def("getPredictedPosition", (Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int))&SPH::SimulationDataPCISPH::getPredictedPosition) // TODO: wont work by reference
            .def("setPredictedPosition", &SPH::SimulationDataPCISPH::setPredictedPosition)

            .def("getPredictedVelocity", (const Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int)const)&SPH::SimulationDataPCISPH::getPredictedVelocity)
            // .def("getPredictedVelocity", (Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int))&SPH::SimulationDataPCISPH::getPredictedVelocity) // TODO: wont work by reference
            .def("setPredictedVelocity", &SPH::SimulationDataPCISPH::setPredictedVelocity)

            .def("getDensityAdv", (const Real (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int)const)&SPH::SimulationDataPCISPH::getDensityAdv)
            // .def("getDensityAdv", (Real& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int))&SPH::SimulationDataPCISPH::getDensityAdv) // TODO: wont work by reference
            .def("setDensityAdv", &SPH::SimulationDataPCISPH::setDensityAdv)

            .def("getPressure", (const Real (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int)const)&SPH::SimulationDataPCISPH::getPressure)
            // .def("getPressure", (Real& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int))&SPH::SimulationDataPCISPH::getPressure) // TODO: wont work by reference
            .def("setPressure", &SPH::SimulationDataPCISPH::setPressure)

            .def("getPressureAccel", (const Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int)const)&SPH::SimulationDataPCISPH::getPressureAccel)
            // .def("getPressureAccel", (Vector3r& (SPH::SimulationDataPCISPH::*)(const unsigned int, const unsigned int))&SPH::SimulationDataPCISPH::getPressureAccel) // TODO: wont work by reference
            .def("setPressureAccel", &SPH::SimulationDataPCISPH::setPressureAccel);

    // ---------------------------------------
    // Class Time Step PCISPH
    // ---------------------------------------
    py::class_<SPH::TimeStepPCISPH, SPH::TimeStep>(m_sub, "TimeStepPCISPH")
            .def_readwrite_static("SOLVER_ITERATIONS", &SPH::TimeStepPCISPH::SOLVER_ITERATIONS)
            .def_readwrite_static("MIN_ITERATIONS", &SPH::TimeStepPCISPH::MIN_ITERATIONS)
            .def_readwrite_static("MAX_ITERATIONS", &SPH::TimeStepPCISPH::MAX_ITERATIONS)
            .def_readwrite_static("MAX_ERROR", &SPH::TimeStepPCISPH::MAX_ERROR)
            .def(py::init<>())
            .def("getMethodName", &SPH::TimeStepPCISPH::getMethodName)
            .def("getNumIterations", &SPH::TimeStepPCISPH::getNumIterations);
}