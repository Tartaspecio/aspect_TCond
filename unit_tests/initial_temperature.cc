// ------------------------------------------------------
//
// SPDX-License-Identifier: GPL-2.0-or-later
//
// SPDX-FileCopyrightText: Copyright (C) 2026 by the ASPECT authors.
//
// This file is part of ASPECT.
//
// Detailed license information governing the code and contributions can be
// found in the LICENSE file and at https://aspect.geodynamics.org/.
//
// ------------------------------------------------------

#include "common.h"

#include <aspect/initial_temperature/interface.h>
#include <aspect/simulator.h>

#include <deal.II/base/parameter_handler.h>


namespace
{
  double
  evaluate_initial_temperature(const bool limit_to_bottom_temperature)
  {
    aspect::ParameterHandler simulator_parameters;
    aspect::Simulator<2>::declare_parameters(simulator_parameters, 0);

    simulator_parameters.enter_subsection("Geometry model");
    simulator_parameters.set("Model name", "box");
    simulator_parameters.leave_subsection();

    simulator_parameters.enter_subsection("Material model");
    simulator_parameters.set("Model name", "simple");
    simulator_parameters.leave_subsection();

    simulator_parameters.enter_subsection("Gravity model");
    simulator_parameters.set("Model name", "vertical");
    simulator_parameters.leave_subsection();

    simulator_parameters.enter_subsection("Boundary temperature model");
    simulator_parameters.set("List of model names", "box");
    simulator_parameters.set("Fixed temperature boundary indicators", "bottom");
    simulator_parameters.enter_subsection("Box");
    simulator_parameters.set("Bottom temperature", "4200");
    simulator_parameters.leave_subsection();
    simulator_parameters.leave_subsection();

    aspect::Simulator<2> simulator(MPI_COMM_SELF, simulator_parameters);

    aspect::ParameterHandler initial_temperature_parameters;
    aspect::InitialTemperature::Manager<2>::declare_parameters(initial_temperature_parameters);
    initial_temperature_parameters.enter_subsection("Initial temperature model");
    initial_temperature_parameters.set("List of model names", "function");
    initial_temperature_parameters.set("List of model operators", "add");
    if (limit_to_bottom_temperature)
      initial_temperature_parameters.set("Limit temperature to bottom boundary temperature", "true");
    initial_temperature_parameters.enter_subsection("Function");
    initial_temperature_parameters.set("Function expression", "5000");
    initial_temperature_parameters.leave_subsection();
    initial_temperature_parameters.leave_subsection();

    aspect::InitialTemperature::Manager<2> initial_temperature_manager;
    initial_temperature_manager.initialize_simulator(simulator);
    initial_temperature_manager.parse_parameters(initial_temperature_parameters);

    return initial_temperature_manager.initial_temperature(dealii::Point<2>());
  }
}


TEST_CASE("Initial temperature can be limited by bottom boundary temperature")
{
  REQUIRE(evaluate_initial_temperature(false) == Approx(5000.0));
  REQUIRE(evaluate_initial_temperature(true) == Approx(4200.0));
}
