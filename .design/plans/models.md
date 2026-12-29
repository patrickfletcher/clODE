# Models and import

**Goal.** Choose which model formats and frameworks clODE should exchange with, and how much to do with a model before generating its kernel. Both questions need exploring. Status is on the [roadmap](../roadmap.md#models-and-import).

## Where things stand

| Input | What happens today |
| --- | --- |
| Python function | [Parsed into a typed syntax tree](../../clode/problem/python.py), then written as OpenCL |
| XPP file | [Read line by line](../../clode/problem/xpp.py) and rewritten as OpenCL text, without the syntax tree |
| OpenCL source | Used as written. The caller supplies the names. |

The syntax tree describes OpenCL code. It knows types and expressions, but not which ones are derivatives, parameters or auxiliaries. Nothing transforms it before it is written out.

An unmerged prototype reads XPP with a [Lark](https://github.com/lark-parser/lark) grammar. It produces Python syntax trees with added nodes for states, parameters, noise, auxiliaries and differential equations.

## Which formats and frameworks?

- What do current projects need to read, and what do they need to write? Candidates include XPP, AUTO, SciPy-style functions and exchange formats such as SBML.
- For XPP, compare finishing the Lark parser, improving the current reader and using another package. Try each on the same set of models.
- What has to survive the exchange: names, order, defaults, initial values, units or run settings?
- Which unsupported features should stop an import with a clear message?

## A shared model representation

Each input format could produce the same internal description of the model: states, parameters, noise, auxiliaries and their expressions. clODE would then generate the kernel from it.

| Possible use | Related work |
| --- | --- |
| Check names, sizes and unsupported features before a build | Import |
| Write a model to another format | Import |
| Simplify expressions and compute repeated ones once | [Kernels](kernels.md) |
| Build the model separately from the solver | [Kernels](kernels.md) |
| Rewrite expressions that lose precision or overflow | [Numerical safeguards](../reference/numerics.md) |
| Pass expressions to a differentiation package and receive a Jacobian | [Numerical methods](numerics.md#jacobians) |
| Describe event conditions and measured quantities | [Custom detectors](../ideas.md#measurements) |

**Questions**

- Which two or three of these uses would justify the work?
- Can Python's own syntax tree or an existing symbolic package do the job?
- How do we show that a rewritten expression is still accurate? Changing its form can change floating-point results.

**Done when** we can recommend which formats to support first, and whether a shared representation is worth building.
