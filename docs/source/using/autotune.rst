Finding the fastest settings
============================

The fastest values of ``ngravtree`` and ``ngpusph`` depend on the number of particles, the
number of threads and the hardware.  The rules behind ``ngravtree = -1`` and
``ngpusph = -1`` (see :doc:`gravity` and :doc:`gpu_sph`) do not involve any timing, so they
do not always make the best choice.  The script
``parallel_bleeding_edge/tools/sph_autotune.py`` runs a few tens of steps of your
simulation with each combination and reports which one is fastest on your machine.  It
requires only Python 3.6 or later.

Running the script
------------------

The script needs a directory that is ready to run, with the executable, ``sph.input``, any
other input files, and either ``sph.init`` (for a new run) or ``restartrad.sph`` (for a
restart).  In that directory, type::

   python3 /path/to/parallel_bleeding_edge/tools/sph_autotune.py --exe ./my_run_gpu_sph --threads 16

By default the code is started with ``mpirun -np 1 --bind-to none``.  Use ``--launch`` to
give the command that you use for your own runs, for example
``--launch "mpirun -np 2 --map-by slot:PE=8 --bind-to core"``.

The fastest settings can change during a run.  Late in a collision, for example, some of the
ejected particles can have thousands of neighbors, and these are treated by the CPUs.  For
a run in which the stars collide or are disrupted, we therefore recommend repeating the
test at a later stage: copy an ``out*.sph`` file from that stage to ``restartrad.sph`` in a
directory that has your ``sph.input``, and run the script there.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Option
     - Meaning
   * - ``--dir``
     - directory of the run (default: the current directory)
   * - ``--exe``
     - executable (default: the only ``*_gpu_sph``, ``*_cpu_sph`` or ``run_sph`` in the
       directory)
   * - ``--launch``
     - command that starts the executable, which is added at the end
   * - ``--threads``
     - number of OpenMP threads per rank (default: ``OMP_NUM_THREADS`` of your environment)
   * - ``--steps``, ``--warmup``
     - number of steps that are timed (30), and number of steps before them that are not (5)
   * - ``--reps``
     - number of times each combination is run (1)
   * - ``--gravity``, ``--sph``
     - values of ``ngravtree`` and ``ngpusph`` to try (``0,2`` and ``0,7``, or ``0,1`` and
       ``0`` for a build without GPU code); ``--gravity keep`` uses only the gravity of your
       ``sph.input``
   * - ``--work``, ``--keep``
     - directory for the test runs (default: ``autotune_<date>_<time>`` in the directory of
       the run), and whether to keep their files
   * - ``--timeout``
     - number of seconds allowed for each test run (600)

What the script does
--------------------

Each combination is run in its own subdirectory, one at a time, and is stopped once enough
steps have been timed.  The files in your directory are not modified.  The subdirectories
are removed at the end unless ``--keep`` is given.  The script also starts the code briefly
with the automatic settings, in order to report what they would choose.

A combination that the code cannot use as requested, such as ``ngpusph = 7`` in a periodic
box, is listed with the reason but is not ranked.

If the mean time per step is more than 10% above the median, then something slowed down
some of the steps, and the combination is run a second time.  If the second run is steady,
only that one is used.  Otherwise the variation is a property of the run, as is the case
with block time steps, and both are used.

The results are printed and also saved as ``autotune.txt`` and ``autotune.csv`` in the work
directory.  The main part is a table such as the following, in which the times are only an
example::

   candidate                 steps   mean ms   median      min      max  vs best    status  note
   ---------------------------------------------------------------------------------------------
   ngravtree=0 ngpusph=0        30     16.02    16.15    14.23    20.37   +15.4%  measured  <- your sph.input
   ngravtree=0 ngpusph=7        30     22.58    22.72    18.54    28.54   +62.6%  measured
   ngravtree=2 ngpusph=0        30     13.88    13.85    12.23    15.53  fastest  measured
   ngravtree=2 ngpusph=7        30     14.95    14.87    12.71    21.44    +7.7%  measured  <- chosen by the automatic values

Below the table, the script gives the lines to put in ``sph.input``.

Interpreting the results
------------------------

The combinations are ranked by their mean time per step.  Those within 3% of each other, or
within the scatter between repetitions if ``--reps`` is larger than 1, are considered
equivalent.  Among equivalent combinations, the script prefers the one that you already
use, then the automatic choice, and then the fastest.

Speed is not the only consideration.  The gravity tree is an approximation, and it does not
conserve angular momentum as well as the direct sum does (see :doc:`gravity`).  If the
fastest combination uses a different type of gravity than your ``sph.input``, the script
therefore gives two recommendations: the fastest with your gravity, and the fastest
overall.  Changing ``ngpusph`` between 0 and 7 changes the results only at the level of
roundoff, although the two runs will not be bit-for-bit the same.

Limitations
-----------

* The times apply only to the machine, the number of ranks and threads, the number of
  particles and the stage of the run that were tested.
* The machine should be otherwise idle.  The script notices another program that slows down
  some of the steps, but not one that slows down all of them.
* With a single repetition, the time of a combination can vary by several percent.  If the
  leading combinations differ by less than 10%, use ``--reps 3``.
* With block time steps (``nblock = 1``), the cost of a step depends on how many particles
  are active, so ``--steps`` should be a few hundred.
* Writing a dump during the timed steps adds the same time to every combination and makes
  their differences look smaller.
* If the initial model takes long to set up, start from a ``restartrad.sph``, because the
  setup is repeated for each combination.
* If the script itself is killed with ``kill -9``, the test run in progress keeps going and
  must be stopped by hand.
