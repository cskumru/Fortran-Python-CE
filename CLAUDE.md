# CLAUDE.md - AI Assistant Guide

## Project Overview

This repository converts Fortran code examples from **"Introduction to Computational Economics Using Fortran"** (Fehr and Kindermann, 2018) into Python implementations. The project serves as an educational resource for computational economists transitioning from Fortran to Python.

**Reference Book**: https://www.ce-fortran.com/

**Status**: Ongoing project

## Repository Structure

```
Fortran-Python-CE/
├── README.md                           # Project description
├── CLAUDE.md                           # This file
│
├── Jupyter Notebooks (Main Content):
│   ├── CE_Fortran_Chapter_01.ipynb     # Introduction to Python
│   ├── CE_Fortran_Chapter_02.ipynb     # Control flow and functions
│   ├── CE_Fortran_Chapter_03.ipynb     # Arrays and matrices
│   ├── CE_Fortran_Chapter_05.ipynb     # Root finding
│   ├── CE_Fortran_Chapter_06.ipynb     # Optimization
│   ├── CE_Fortran_Chapter_07.XX.ipynb  # Numerical integration (5 parts)
│   ├── CE_Fortran_Chapter_08.ipynb     # OOP and parallel processing
│   ├── CE_Fortran_Chapter_09.ipynb     # Dynamic programming basics
│   ├── CE_Fortran_Chapter_10.X.ipynb   # Life-cycle models (6 parts)
│   └── CE_Fortran_Chapter_11.X.ipynb   # Advanced models (2 parts)
│
├── Core Python Modules:
│   ├── DiscretizeTools.py              # Discretization methods for distributions
│   ├── linear.py                       # Linear interpolation utilities
│   ├── simulate.py                     # AR process simulation
│   ├── ToolBox.py                      # General utility functions
│   └── test.py                         # Life-cycle model implementation
│
└── Solution Book/                      # Standalone solution scripts
    ├── DiscretizeTool.py               # Alternative discretization module
    └── Sol_progXX_XX.py                # Individual problem solutions (60+ files)
```

## Key Modules

### DiscretizeTools.py
Core discretization functions for probability distributions:
- `NormalDiscrete1(n, mu, sigma)` - Discretize univariate normal distribution
- `NormalDiscrete2(n, mu, sigma, rho)` - Discretize bivariate normal distribution
- `log_normal_discrete(n, mu, sigma)` - Discretize lognormal distribution
- `rouwenhorst(rho, sigma, N, weight)` - AR(1) process approximation via Rouwenhorst method
- `grow_grid(left, right, growth, n)` - Create exponentially growing grid points

### linear.py
Grid interpolation utilities:
- `GridInvGrow(x, left, right, growth, n)` - Inverse of growing grid points
- `LinintGrow(x, left, right, growth, n)` - Linear interpolation on growing grids
- `GridInvEqui(x, left, right, n)` - Inverse of equidistant grid points
- `LinintEqui(x, left, right, n)` - Linear interpolation on equidistant grids

### simulate.py
- `simulate_AR(π, η, T, index)` - Simulate AR process with discretized states

### ToolBox.py
- `SortOrder(a)` - Sort array and return new ordering indices

## Dependencies

The project relies on standard scientific Python packages:
- **numpy** - Numerical computing and array operations
- **scipy** - Optimization and scientific algorithms (especially `scipy.optimize`)
- **matplotlib** - Plotting and visualization
- **math** - Standard mathematical functions

No formal `requirements.txt` exists. Install dependencies manually:
```bash
pip install numpy scipy matplotlib
```

## Coding Conventions

### Naming Conventions
- **Functions**: PascalCase for main functions (e.g., `NormalDiscrete1`, `GridInvGrow`)
- **Variables**: Greek letters for economic parameters (e.g., `γ`, `β`, `η`, `ρ`, `σ`, `ν`, `ξ`, `ϕ`, `π`)
- **Arrays**: Descriptive names with economic meaning (e.g., `prob`, `nodes`, `transitions`)

### Documentation Style
Functions include docstrings with:
- Brief description
- Input parameters with types and defaults
- Output description
```python
def function_name(param1, param2=default):
    """
    Brief description of the function.

    Input:  param1: description
            param2: description, default is X
    Output: result: description
    """
```

### Error Handling
- Use `assert` for input validation with descriptive messages
- Raise `ValueError` for invalid inputs
- Raise `RuntimeError` for convergence failures

```python
assert left < right, 'Left interval point must be less than right interval point'
if sigma < 0.0:
    raise ValueError("Sigma should have non-negative value")
```

### NumPy Patterns
- Use vectorized operations over explicit loops when possible
- Matrix multiplication via `@` operator
- Transpose via `.T` attribute
- Array creation with `np.zeros()`, `np.linspace()`, `np.arange()`

## Jupyter Notebook Conventions

### Structure
Each notebook corresponds to a chapter and contains:
1. Markdown cells with chapter/program references (e.g., "Program 1.17")
2. Code cells implementing the Fortran algorithms in Python
3. Output cells showing results and visualizations

### Naming Pattern
- `CE_Fortran_Chapter_XX.ipynb` - Main chapter notebooks
- `CE_Fortran_Chapter_XX (Polished).ipynb` - Cleaned versions
- `CE_Fortran_Chapter_XX (OBJ).ipynb` - Object-oriented implementations
- `ChapterX_refined version.ipynb` - Alternative refined implementations

## Development Workflow

### Running Notebooks
```bash
jupyter notebook
# Or
jupyter lab
```

### Running Python Scripts
```bash
python DiscretizeTools.py
python "Solution Book/Sol_prog01_01.py"
```

### Testing
No formal test framework is used. Testing is done through:
- Running notebooks and verifying outputs
- Comparing results with original Fortran outputs
- Manual validation of numerical results

## AI Assistant Guidelines

### When Working on This Repository

1. **Preserve Greek variable names** - Economic models use standard Greek notation (β, γ, ρ, σ, etc.). Do not rename these to ASCII equivalents.

2. **Maintain Fortran reference comments** - Keep references to original Fortran programs (e.g., "Program 9.10") for traceability.

3. **Follow existing function naming** - Use PascalCase for function names matching the existing style.

4. **Verify numerical accuracy** - When modifying algorithms, ensure numerical results match expected outputs.

5. **Keep imports minimal** - Only import numpy, scipy, matplotlib as needed. Avoid introducing new dependencies.

6. **Preserve notebook structure** - Maintain the chapter-based organization when adding new content.

7. **Document economic context** - Include brief explanations of economic concepts when adding new implementations.

### Common Tasks

**Adding a new program implementation:**
1. Create a new code cell in the appropriate chapter notebook
2. Reference the original Fortran program number
3. Implement the algorithm using existing utility functions from core modules
4. Include visualization if the original Fortran code produces graphs

**Fixing a bug:**
1. Trace the issue to the specific function
2. Verify against the original Fortran implementation
3. Test with known inputs/outputs
4. Ensure changes don't break dependent notebooks

**Adding a new utility function:**
1. Add to the appropriate core module (DiscretizeTools.py, linear.py, etc.)
2. Include full docstring with input/output documentation
3. Add input validation with assert statements
4. Test in isolation before using in notebooks

## Subject Matter Context

This repository implements computational economics algorithms including:

- **Discretization methods** for continuous probability distributions
- **Dynamic programming** for optimal decision problems
- **Life-cycle models** with labor supply, savings, and retirement
- **Stochastic processes** (AR(1), Markov chains)
- **Numerical methods** (root finding, optimization, integration)
- **Grid-based interpolation** for value function approximation

Understanding these economic concepts helps when modifying or extending the code.
