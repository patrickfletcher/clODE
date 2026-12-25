# Technical references

Use the [package map](../package_state.md) for file locations. Follow the question you need to answer.

| Question | Reference |
| --- | --- |
| What belongs in clODE? | [Project principles](project_principles.md) |
| Which layer owns this state or setting? | [Ownership](semantic_layout_audit.md) · [Result invalidation](solver_state_implementation_plan.md) · [Compatibility](compatibility_boundary_audit.md) |
| Which member does a value describe? | [Member indexing and device layout](pyopencl_leverage_audit.md#member-indexing-and-device-layout) · [Safe readback](pyopencl_leverage_audit.md#output-validity-and-readback) |
| What happens after an early stop? | [Current time contract](continuation_timebase_note.md) · [Proposed completion and chunking](chunked_execution_audit.md) |
| What does an observer measure? | [Definition and history](observer_concept_audit.md) · [Channels](observer_event_feature_variable_contract.md) · [Event placement](ode_event_interpolation_note.md) · [Returned fields](observer_readout_audit.md) |
| What should a numerical change preserve? | [Floating-point review](single_precision_ode_solver_guide.md) · [clODE time and accumulation](single_precision_numerics_note.md) · [Test design](testing_audit.md) |
| How should we explain or substantiate a claim? | [Public writing](public_surfaces_plan.md) · [Site structure](docs_layout_plan.md) · [Paper evidence](joss_audit.md) |
