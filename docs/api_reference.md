# API Reference

Start with [Getting Started](getting_started.md) for a complete solve. Use this page to look up the public Python types.

## Simulators

::: clode.Simulator

::: clode.FeatureSimulator

::: clode.TrajectorySimulator

## Results and Configuration

::: clode.ObserverOutput

::: clode.TrajectoryOutput

::: clode.Stepper

::: clode.SolverParams

::: clode.Observer

::: clode.SolverStatus

## Observer configuration

See [feature extraction](feature_extraction.md) for choosing and configuring a detector and [observers](observers.md) for event definitions.

::: clode.SummaryObserverSelection

::: clode.ThresholdCrossingConfig

::: clode.EventDirection

::: clode.SchmittTriggerConfig

::: clode.LocalMaximumConfig

::: clode.NeighborhoodReturnConfig

::: clode.ObserverParams

## Runtime Query

::: clode.query_opencl

::: clode.print_opencl

::: clode.configure_logging

::: clode.get_logger

::: clode.CLDeviceType

::: clode.CLVendor

::: clode.DeviceInfo

::: clode.PlatformInfo

## Problem Definition and Conversion

::: clode.InitialValueProblem

::: clode.OpenCLConverter

::: clode.convert_str_to_opencl

::: clode.convert_xpp_file

::: clode.read_ode_parameters

::: clode.format_opencl_rhs
