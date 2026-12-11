# CLAUDE.md — Coding conventions for utils4VASP

utils4VASP is a set of stand-alone Fortran programs (`*.f90`, built with the
`Makefile`) and Python 3 scripts (`*.py`) for setting up and evaluating VASP
calculations. Each file is one self-contained command-line tool.

**Rule #1:** New or changed code must look exactly like the existing code,
which was written by hand. Copy the house style described below, even where it
goes against modern "best practice" (no `intent`, no `parameter` constants, no
docstrings, no type hints, no `argparse`, no `main()` function). Do not reformat,
re-indent or "clean up" code you were not asked to change. When this document and
the file you are editing disagree, follow the file.

---

## 1. General (both languages)

- **License header:** every source file starts with the same MIT license block
  (`utils4VASP - Utility scripts and programs ...`, the copyright for
  Julien Steffen / Andreas Mölkner / Maximilian A. Bechtel, and the full
  permission text). Put a blank comment line after it, then a short program
  description in this form:
  ```
  !    program_name: One-sentence description of what it does,
  !      continuation lines are indented by two extra spaces
  !
  ```
  (In Python, use `#` instead of `!`, with `#!/usr/bin/env python3` as line 1.)
- **The `-overview` block:** every program first checks for `-overview`, prints
  the same list of all utils4VASP tools and then exits. If you add or rename a
  tool, update this list in **every** Fortran and Python file (and in `README.md`
  and the `install` target of the `Makefile`).
- **Help text:** after the overview check, every program prints a banner
  `" *** utils4VASP -- utility scripts and programs for VASP ***"` and then a
  description of every command-line keyword, with an example for each one.
  A new keyword must be added to this help text.
- **Command-line syntax:** keywords are `-keyword` (flag) or `-keyword=value`
  / `-keyword=a,b,c` (lists separated by commas). There are no input files with
  keywords, and no positional arguments.
- **Language of messages and comments:** plain English sentences, often
  starting with a capital letter and ending with `!` for errors or user hints
  (`"Please give at least one of the possible commands!"`). Program progress is
  shown as `"Read in the trajectory from XDATCAR..."` followed later by
  `"completed!"` / `" done!"`.
- **Indentation: 3 spaces** per level in both Fortran and Python. Never tabs.
- **Spacing:** compact. In most places there are no spaces around `=`, no
  spaces after commas in argument lists and index expressions:
  `xyz(:,j,i)`, `np.zeros((natoms,3))`, `nelems=nelems+1`.
- **External tools** are called through the shell (`system(...)`,
  `call chdir(...)` in Fortran, `os.system(...)` in Python), for example
  `wc -l`, `grep`, `mkdir`. Doing this is normal in this repository.
- Line length: keep to about 100 characters; never more than 132 in Fortran.

---

## 2. Fortran conventions

### 2.1 File / program layout
Use this order:
1. License header and program description (see §1).
2. Optionally `module <prog>_mod` holding the **global** variables that the main
   program and its subroutines share (see `analyze_md.f90`). Each variable gets
   an inline comment. Subroutines get access through `use <prog>_mod`.
3. `program <name>`, then `implicit none` on the next line, then all
   declarations, then executable code. There is no blank line between
   `program` and `implicit none`.
4. The `-overview` loop, then the help text written with `write(*,*)`.
5. Sections of the main program are labelled with upper-case "PART" banners:
   ```fortran
   !
   !    PART A: Read in the command line arguments !!!!!!!!!!!!!!!!
   !
   ```
6. A goodbye message at the end, e.g.
   `write(*,*) "modify_xdatcar has finished all tasks, goodbye!"`.
7. `end program <name>`.
8. **Subroutines come after `end program`** as external procedures. Do not use
   `contains` or module procedures. Always close them with
   `end subroutine <name>` (name included), with `return` on the line before it
   after a blank line:
   ```fortran

   return
   end subroutine coord_bond
   ```

### 2.2 Capitalization
- Everything is **lower case**: keywords, intrinsics, variables
  (`implicit none`, `allocate`, `write`, `end do`). Upper case appears only
  inside strings and in comment banners (`PART A`, `SUBROUTINE CALCULATE_RDF`).
- Exception: old routines copied from elsewhere (`elem`, `atomname`,
  `matinv3`, which come from Caracal / QMDFF / Fortran Wiki) use mixed case and
  `IMPLICIT DOUBLE PRECISION`. Leave them as they are and do not copy that style
  into new code.

### 2.3 Declarations
- Write `type::name` with **no spaces around `::`**, several names per line
  when they belong together:
  ```fortran
  integer::i,j,k,l,m
  integer::readstat,openstat,counter,endl
  real(kind=8)::a_vec(3),b_vec(3),c_vec(3)
  real(kind=8),allocatable::xyz(:,:,:)
  character(len=2),allocatable::el_names(:)
  character(len=120)::a120
  logical::print_xyz,print_npt
  ```
- Real numbers are always `real(kind=8)`. Never use `double precision`,
  `real*8`, `real(dp)` or kind parameters.
- Character lengths are written as `character(len=N)`.
- Dynamic arrays use `allocatable` with `(:)` deferred shape. Dummy arguments
  use explicit shapes: `real(kind=8)::xyz(3,natoms,nframes)`.
- **No `intent(...)`**, no `parameter` constants, no derived types. Constants
  such as `pi` are ordinary variables that get a value in the code
  (`pi=3.141592653589793238`).
- Loop counters `i,j,k,l,m` come first. In larger routines, declarations get a
  short inline comment: `integer::nframes  ! current local number of frames`
  (two spaces, `!`, one space, lower-case text).
- Declare all variables at the top of the program unit. Blank lines inside the
  declaration block may be used to group variables.
- Dummy arguments are declared like local variables, inside the same block.

### 2.4 Naming
- `snake_case`, all lower case, short and abbreviated.
- Common names to reuse: `natoms`, `nelems`, `nframes`, `el_names`, `el_nums`,
  `at_names`, `xyz`, `a_vec`/`b_vec`/`c_vec`, `xlen`/`ylen`/`zlen`,
  `xlens(:)` (NpT per-frame), `factor` (POSCAR scaling), `time_step`.
- Suffixes: `_act` = current value inside a loop (`r_act`, `charge_act`,
  `task_act`), `_read` = raw read-in buffer, `_num`/`_nums` = counts, `_list`,
  `_vec`, `_tmp`, `_old`/`_new`.
- Placeholder and buffer variables: `adum`, `cdum`, `rdum`, `idum`,
  `rdum1,rdum2`, `atest`, and character line buffers named after their length
  (`a120` → `character(len=120)`, `a220` → `character(len=220)`).
- Status variables: `readstat`, `openstat`, `status`, `alloc_stat`,
  `alloc_err`.
- Logical switches for tasks: verb_noun / switch_noun (`print_xyz`,
  `shift_cell`, `calc_rdf`, `switch_bader`, `remove_mode`).
- Subroutines: lower-case verb_noun (`calculate_rdf`, `track_atom_pos`,
  `calc_bader`, `read_arguments`).

### 2.5 Control flow and expressions
- Use the **old-style comparison operators with spaces around them**:
  `.eq. .ne. .lt. .gt. .le. .ge.` — not `== /= < >`.
  ```fortran
  if (readstat .ne. 0) then
  ```
- Conditions are always in parentheses. In combined conditions, each part
  usually gets its own parentheses:
  `if ((ig .le. rdf_bins) .and. (ig .ge. 1)) then`.
- Block ends are written as two words: `end do`, `end if`, `else if`. Never
  `enddo`/`endif`. No `goto`, no labelled `continue`, no `select case`. Long
  `if / else if` chains are fine.
- Normal loops have no spaces: `do i=1,natoms`. The only exception is the
  command-line idiom `do i = 1, command_argument_count()` (keep it exactly as
  written).
- Real literals always take a `d0` suffix: `0.d0`, `1.d0`, `0.5d0`, `2.0d0`,
  `100d0`. Integers are converted with `real(...)`, e.g.
  `real(i)/real(nframes)`.
- Line continuation: put `&` at the end of the line **and** a leading `&` on
  the continued line, indented further:
  ```fortran
  dist = sqrt((diff_vec(1))**2 + &
        & (diff_vec(2))**2 + (diff_vec(3))**2)
  ```
- Whole-array operations (`rdf_plot=0.d0`, `eval_stat=.false.`, `sum(...)`)
  are used freely next to explicit loops.

### 2.6 Command-line argument parsing (standard pattern)
Each keyword gets its own loop over all arguments, preceded by a comment block
and a default value:
```fortran
!
!    The multiplication of unit cells
!
multiply_cell=.false.
multiply_vec=1
do i = 1, command_argument_count()
   call get_command_argument(i, arg)
   if (trim(arg(1:10))  .eq. "-multiply=") then
      read(arg(11:),*,iostat=readstat) multiply_vec
      multiply_cell=.true.
      if (readstat .ne. 0) then
         write(*,*)
         stop "Check the command -multiply=..., something went wrong!"
         write(*,*)
      end if
   end if
end do
```
Note the two spaces before `.eq.` in this idiom, and the substring indices,
which must match the length of the keyword exactly.

### 2.7 I/O
- Screen output is list-directed: `write(*,*) "text",value`. Use
  `write(*,*)` alone for a blank line. Indent sub-items with leading spaces
  inside the string (`" -shift=a,b,c : ..."`, `"  * Track atom "`).
- Formatted output only where alignment matters, for example
  `write(*,'(a,i4,a)') "  ... ",j*10,"% done "` or `write(13,'(2f19.10)')`.
- Files are opened with **hard-coded numeric units**, closed straight after
  use:
  ```fortran
  open(unit=14,file="XDATCAR",status="old",iostat=openstat)
  open(unit=13,file="RDF_"//trim(el_names(i))//".dat",status="replace")
  ```
  Use `status="old"` for reading and `status="replace"` for writing. Never use
  `newunit`.
- Header lines in data files start with `#` (gnuplot-readable).
- Results of a task often go into their own folder:
  `call system("mkdir RDFs")`, `call chdir("RDFs")`, ..., `call chdir("..")`.
- For long loops, print progress in 10 % steps with `logical::eval_stat(10)`,
  using the existing pattern in `modify_xdatcar.f90` / `analyze_md.f90`.

### 2.8 Error handling
- No error codes and no exceptions. On a fatal error, print an explanatory
  message and **`stop`**. Either:
  ```fortran
  if (openstat .ne. 0) then
     stop "ERROR! The file 'XDATCAR' could not been found!"
  end if
  ```
  or (more common for messages over several lines):
  ```fortran
  if (read_freq .lt. 1) then
     write(*,*) "The read-in frequency must be at least 1!"
     stop
  end if
  ```
- Every `read` from user input or from a file that may be malformed uses
  `iostat=readstat`, followed by `if (readstat .ne. 0) then`. Loops that read
  until end of file use `if (readstat .ne. 0) exit`.
- Check input files with `iostat=openstat` on `open`, or with
  `inquire(file=...,exist=...)`.
- Large allocations check `stat=alloc_stat,errmsg=alloc_err` and tell the user
  what to do:
  ```fortran
  allocate(xyz(3,natoms,nframes),stat=alloc_stat,errmsg=alloc_err)
  if (alloc_stat .ne. 0) then
     write(*,*) "Allocation of xyz array failed:",trim(alloc_err)
     write(*,*) "Please read in a smaller trajectory or increase memory!"
     stop
  end if
  ```
- Programs that keep a log file (e.g. unit 34 in `mlff_select.f90`) write
  every error message to both `*` and the log unit.
- Check that a value makes sense right after it is read
  (`if (grad_frac .lt. 0.0 .or. grad_frac .gt. 1.0) then ... stop`).

### 2.9 Comments
- Comments are frequent (about one comment line for every five code lines).
  Every logical step gets a comment.
- **Standard comment block** (most common form): an empty `!` line, the text
  indented by 4–5 spaces after `!`, and another empty `!` line:
  ```fortran
  !
  !    Read in the cell dimensions
  !
  ```
  Continuation lines of a comment may be indented two more spaces.
- **Comment blocks always start in column 1**, even inside deeply nested code.
  The code around them keeps its own indentation:
  ```fortran
           do k=1,el_nums(m)
              diff_vec=pos1-pos2
  !
  !     Correct the x component
  !
              do while (abs(diff_vec(1)) .gt. xlens(i)/2.d0)
  ```
- Short inline comments after code: two spaces, then `!` and one space
  (`read(14,*) factor   ! the global geometry conversion factor`).
- Code that is no longer used is commented out with `!` at column 1, not
  deleted.
- **Subroutine headers.** Use the style already in the file:
  - `analyze_md.f90` style (banner):
    ```fortran
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    SUBROUTINE CALCULATE_RDF
    !    Calcuate radial distribution functions and integrated
    !    number of neighbors for all element combinations
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ```
  - Elsewhere (`analyze_dft.f90`, `modify_xdatcar.f90`, `mlff_select.f90`):
    ```fortran
    !
    !    calc_bader: evaluates the result of a Bader charge calculation
    !      after preprocessing the VASP calculation results ...
    !
    ```
    If the routine was taken from another code, add the source in the header
    (`!     part of EVB --> Taken from Caracal (J. Steffen et al.)`).
- Leave one or two blank lines between subroutines.

---

## 3. Python conventions

### 3.1 Script layout
- Scripts are **procedural and run top to bottom**. There is no
  `if __name__ == "__main__":` and no `main()`. The few functions are defined at
  module level, part-way through the script, close to where they are first
  needed. Classes are rare (only `IL_Molecule` in `build_adsorb.py`); do not
  add new ones without a strong reason.
- Order: shebang, license header, description, imports, `-overview` block,
  help text in a `print('''...''')`, defaults for the job flags, argument
  parsing, check that at least one job was given, read the input files, do the
  jobs, write the output, final message.
- Imports: one per line, standard library first, then
  `import numpy as np`, `from numpy import linalg as LA`, scipy/ase. Use
  `import x` / `from x import y`, never `import *`.
- End with a success message:
  ```python
  print ('''
   Execution of modify_poscar.py successfully finished!
   File POSCAR_mod has been written!
     ''')
  ```

### 3.2 Indentation and spacing
- **3 spaces** per indentation level, the same as Fortran (one file uses 2 and
  two use 4; follow whichever file you are editing).
- Simple assignments have no spaces around `=`: `multiply_job=False`,
  `natoms=natoms+elem_num[i]`. Spaces are used with method chains and
  read-in lines (`line = infile.readline().rstrip("\n")`). Follow the code
  around the change.
- No spaces after commas in calls and indexing: `np.zeros((natoms,3))`,
  `xyz[i][j]`, `trans_frac2cart(xyz,natoms,a_vec,b_vec,c_vec)`.
- Index 2-D NumPy arrays as `xyz[i][j]`, not `xyz[i,j]`.
- Plain explicit `for i in range(n):` loops, usually nested over atoms and
  coordinates, rather than vectorised NumPy expressions or comprehensions.
- Conditions with several parts are wrapped in parentheses and continued over
  several lines:
  ```python
  if ((not multiply_job) and (not shift_job) and (not frac2cart)
      and (not writexyz) and (not freeze)):
  ```
  Single conditions may also be in parentheses: `if (move):`. A backslash `\`
  is used for continuing long arithmetic lines.

### 3.3 Naming
- Same vocabulary as the Fortran code, all `snake_case` lower case:
  `natoms`, `nelem`, `elements`, `elem_num`, `names`, `xyz`, `a_vec`,
  `b_vec`, `c_vec`, `sys_scale`, `coord_select`, `selective`, `cartesian`.
- Job switches: `<task>_job=False` or a plain logical (`frac2cart=False`,
  `freeze=False`); lists parsed from arguments: `<task>_list`.
- Argument parsing variables: `param`, `actval`. Loop counters `i`, `j`, `k`.
  Read-in buffers: `line`, `line_split`, `a_read`, `xyz_read`.
- Functions: lower-case snake_case (`trans_frac2cart`, `get_ediff`,
  `restart_frames`); abbreviations in upper case are allowed (`COM`).
- Never use type hints or docstrings.

### 3.4 Command-line parsing (standard pattern)
```python
for arg in sys.argv:
   if re.search("=",arg):
      param,actval=arg.split("=")
      if param == "-multiply":
         multiply_list=actval.split(",")
         multiply_job=True
      if param == "-remove_dist":
         dist_remove=float(actval)
   else:
      param=arg
      if param == "-frac2cart":
         frac2cart=True
```
Use separate `if` statements (not `elif`) for each keyword. Do not use
`argparse`.

### 3.5 Strings and output
- Use **double quotes** for strings. Triple single quotes `'''` are used for
  help text and template blocks (INCAR templates in `gen_incar.py`).
- Messages printed to the screen start with **one leading space**:
  `print(" The POSCAR file has selective dynamics.")`. Print a blank line with
  `print(" ")`, or with `\n` inside the string
  (`print("\n The POSCAR file could be located.\n")`).
- Build strings by concatenation with `+` and `str(...)`. For aligned
  numbers, use `"{:18.11f}".format(x)`. Do not use f-strings in the main
  scripts (they appear in only a few places).
- Files: for writing use `with open("POSCAR_mod","w") as f:` and `f.write(...)`.
  For reading, the existing pattern is `poscar_in = open(name,"r")` and then
  `with poscar_in as infile:`, reading line by line with
  `infile.readline().rstrip("\n")` and `.split()`. Some scripts redirect
  `sys.stdout` to a file and `print` the output; keep that when editing them.

### 3.6 Error handling
- On fatal errors, print an explanatory message (with leading space) and call
  **`sys.exit(1)`**. `sys.exit(0)` is used for normal early exits
  (`-overview`). Never use `raise`, and do not define custom exceptions.
  ```python
  if os.path.isfile(poscar_name):
     print("\n The POSCAR file could be located.\n")
  else:
     print("\n No POSCAR file could be found! \n")
     sys.exit(1)
  ```
- Check that input files exist with `os.path.isfile(...)` /
  `os.path.isdir(...)` before opening them.
- `try`/`except` is used only around parsing that may fail. Usually this means
  `except Exception as e:` (or a specific error such as `IndexError` or
  `FileNotFoundError`) followed by `break`, or a message plus `sys.exit(1)`.
- Check the arguments right after parsing, with a message that names the
  keyword and its syntax: `"Please give the name of the first POSCAR file with
  -min1=[name]"`.

### 3.7 Comments
- Comments are frequent (about one comment line for every five code lines).
- **Section comment block** (same form as Fortran), starting at column 0 even
  inside indented code:
  ```python
  #
  #    Select by element: Set all atoms of one or several elements true
  #
  ```
- **One-line step comments** at column 0 for top-level code, starting with a
  capital letter: `# Read in the POSCAR file`,
  `# Check if the POSCAR file exists`. Inside blocks they follow the code
  indentation and are often lower case: `   # read in the lattice vectors a,b and c`.
- Inline comments: after the code, one or two spaces then `# `
  (`sys_scale = float(line)  # the global lattice scaling factor`).
- Functions are introduced by a comment before `def`, not by a docstring:
  ```python
  # F1: FRAC2CART
  def trans_frac2cart(xyz,natoms,a_vec,b_vec,c_vec):
  ```
  or with a `#` block that explains the purpose.
- Major parts of long scripts may be separated by a `####...` rule followed by
  `#     BUILD JOB` (see `manage_neb.py`).

---

## 4. Checklist for every change
1. 3-space indentation, no tabs, nothing reformatted that you did not change.
2. Fortran: lower case, `type::name`, `real(kind=8)`, `.eq.`-style operators,
   `end do`/`end if`, `d0` literals, no `intent`.
3. Python: double quotes, messages with a leading space, `sys.exit(1)` on
   errors, compact spacing, no f-strings / type hints / docstrings.
4. New keyword → default value, parsing loop/branch, input check, entry in the
   help text.
5. New tool → license header, `-overview` block, and the overview list updated
   in all tools, `README.md` and the `Makefile`.
6. Comment blocks `!`/`#` + text + `!`/`#` at column 1 before every logical
   step.
7. Fortran: compile with `make` (gfortran `-O2 -m64`) and check it builds
   without errors.

## 5. Change documentation
- Maintain a file named `changelog_ai.txt` in the root
  directory of the project.
- Document every task that results in modifications to
  the project files.
- Append a new entry to the end of the changelog after
  completing each task.
- Each entry must contain:
  1. Current date and time (YYYY-MM-DD HH:MM:SS).
  2. Git hash of the current state and commit name/description 
     (see section 6).
  3. Original user request, quoted verbatim.
  4. Brief summary of the implemented changes.
  5. List of all created, modified, renamed or deleted files.
  6. Affected line numbers in each modified file.
  7. Names of affected functions, subroutines or modules.
  8. Detailed description of each individual modification
     and its purpose.
  9. Scientific and numerical assumptions, if applicable.
  10. Potential side effects or compatibility issues.
  11. Compilation and testing performed, including results.
  12. Remaining limitations or unresolved issues.
- For modified files, report line numbers as they appear
  after the modifications. For deleted code, report the
  original line numbers and identify them as such.
- Determine line numbers from the actual source files
  rather than estimating them.
- Document all modifications, including minor bug fixes,
  formatting changes and changes to comments.
- Never overwrite, shorten or delete previous changelog
  entries.
- Do not document modifications to changelog.txt itself.
- Do not claim that compilation or testing was successful
  unless it was actually performed.
- If a task is interrupted or only partially completed,
  document the changes already made and mark the entry
  as incomplete.
- Before completing a task, verify that all modifications
  have been documented in changelog.txt.

## 6. Git version control

### 6.1 Branch management
- Perform all AI-assisted development on the claude-dev
  branch or explicitly approved feature branches.
- Before modifying any files, verify the current branch
  and inspect the working tree using git status.
- Never modify the main branch directly.
- Never merge changes into main without explicit
  user approval.
- Do not overwrite or include pre-existing user changes
  in AI-generated commits.

### 6.2 Commit policy
- Create a separate Git commit after each completed
  development task.
- For larger tasks, create additional commits after
  logically distinct implementation steps.
- Each commit should represent a coherent and preferably
  compilable state of the program.
- Prefix all AI-generated commit messages with [Claude].
- Use descriptive commit messages explaining the purpose
  of the modification.
- Include the corresponding `changelog_ai.txt` entry in
  the same commit.
- Record the original user request, relevant scientific
  assumptions and testing status in the changelog.
- Stage only files modified as part of the current task.
- Review the Git diff before creating a commit.

### 6.3 Remote repository
- Push completed commits to origin/claude-dev only
  after explicit user approval.
- Never push directly to main.
- Never use force-push.
- Never rewrite, amend, squash or delete existing
  commits without explicit user approval.
- Never commit credentials, private data, compiled
  binaries or large simulation output files.

### 6.4 Final verification
- Report the commit hash after each completed task.
- Report whether the commit has been pushed to GitHub.
- Clearly report compilation failures, failed tests
  and incomplete implementations.
- Do not conceal failed implementations by deleting
  their commit history.
