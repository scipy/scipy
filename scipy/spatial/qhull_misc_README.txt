Qhull modifications distributed with SciPy
==========================================

SciPy includes Qhull 2020.2 (8.0.2), available from https://www.qhull.org/
and https://github.com/qhull/qhull/tree/2020.2. The Qhull license is reproduced
in scipy/spatial/COPYING_QHULL.txt and
subprojects/qhull_r/libqhull_r/COPYING.txt. This notice records the authors,
dates and reasons for modifications, as requested by clause 3 of that license.

SciPy's replacement for qh_new_qhull
------------------------------------

The function qh_new_qhull_scipy in scipy/spatial/qhull_misc.c is derived from
qh_new_qhull in Qhull's user_r.c. It accepts a feasible point directly for
halfspace intersection, instead of requiring its coordinates in the Qhull
command string. The copied function and its modifications remain covered by
the Qhull license.

- 2016-08-15, Hervé Audren: added the explicit feasible-point argument and
  copied its coordinates into Qhull's feasible_point array for
  HalfspaceIntersection (commit 5db94c5018fcd78b5b55430df071bbcef75b34f8).
- 2017-02-15, Christoph Gohlke: moved declarations to the start of the block
  to fix compilation with MSVC 9 and 10
  (commit b1044ec7b0de5141e3521fc67fbee8e582505727).
- 2019-07-07, Pauli Virtanen: carried the feasible-point modification into
  a separate function named qh_new_qhull_scipy when updating to Qhull 2019.1,
  so that SciPy could keep the upstream Qhull sources separate
  (commit c7e7713358208eee4a0367f871c4b72d6d0edeb5).
- 2020-09-20, Dima Pasechnik: included qhull_ra.h to obtain the required
  function declarations and fix compilation with Xcode 12
  (commit de679debba8652492ba1e50b7cd8a82808f056f5).
- 2021-06-30, Gagandeep Singh: removed the local trace1 redefinition so the
  function uses Qhull's tracing macro
  (commit 332381a660ef2880b04ea86035825241da13f513).
- 2025-05-15, Lucas Colley and Ralf Gommers: updated the include and source
  paths for the Qhull subproject move and support for system Qhull builds
  (commit 6d699dded4423e4ff9ac97eff9f4912ed24964fa).

The following patch shows the feasible-point change to the upstream function;
SciPy compiles it separately under the name qh_new_qhull_scipy.

--- a/subprojects/qhull_r/libqhull_r/user_r.c
+++ b/subprojects/qhull_r/libqhull_r/user_r.c
@@ -122,7 +122,7 @@
     An example of using qh_new_qhull is user_eg_r.c
 */
 int qh_new_qhull(qhT *qh, int dim, int numpoints, coordT *points, boolT ismalloc,
-                char *qhull_cmd, FILE *outfile, FILE *errfile) {
+                char *qhull_cmd, FILE *outfile, FILE *errfile, coordT* feaspoint) {
   /* gcc may issue a "might be clobbered" warning for dim, points, and ismalloc [-Wclobbered].
      These parameters are not referenced after a longjmp() and hence not clobbered.
      See http://stackoverflow.com/questions/7721854/what-sense-do-these-clobbered-variable-warnings-make */
@@ -158,7 +158,26 @@
       /* points is an array of halfspaces,
          the last coordinate of each halfspace is its offset */
       hulldim= dim-1;
-      qh_setfeasible(qh, hulldim);
+      if(feaspoint)
+      {
+        coordT* coords;
+        coordT* value;
+        int i;
+        if (!(qh->feasible_point= (pointT*)qh_malloc(hulldim * sizeof(coordT)))) {
+          qh_fprintf(qh, qh->ferr, 6079, "qhull error: insufficient memory for 'Hn,n,n'\n");
+          qh_errexit(qh, qh_ERRmem, NULL, NULL);
+        }
+        coords = qh->feasible_point;
+        value = feaspoint;
+        for(i = 0; i < hulldim; ++i)
+        {
+          *(coords++) = *(value++);
+        }
+      }
+      else
+      {
+        qh_setfeasible(qh, hulldim);
+      }
       new_points= qh_sethalfspace_all(qh, dim, numpoints, points, qh->feasible_point);
       new_ismalloc= True;
       if (ismalloc)

Backported fix in the vendored Qhull library
--------------------------------------------

subprojects/qhull_r/libqhull_r/poly2_r.c also contains a backported fix to
qh_initialhull: supply the missing distance and facet-ID arguments to a
trace1 format string. This avoids undefined behavior when tracing is enabled.

- 2025-08-07, Elliott Sales de Andrade: authored the upstream format-string
  fixes in commit 1b67ec9046d2f6721a6fbdd2fe55adb44ec23c06:
  https://github.com/qhull/qhull/commit/1b67ec9046d2f6721a6fbdd2fe55adb44ec23c06
- 2025-10-23, Lucas Roberts and Lucas Colley: applied the minimal
  qh_initialhull fix to SciPy's vendored Qhull 2020.2 to address the
  format-string issue reported by code scanning
  (commit 97c2fda15f8177ecbe2865d501b25538b8d2cf87;
  https://github.com/scipy/scipy/pull/23829).

The patch and its upstream attribution are retained in the source distribution
at subprojects/qhull_r/patches/poly2rc.patch. This notice also accompanies
binary distributions, which do not include that patch file.
