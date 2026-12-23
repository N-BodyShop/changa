#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ(2.59)
AC_INIT([ChaNGa], [3.5], [changa-users@u.washington.edu])
AC_DEFINE_UNQUOTED([NBODY_PACKAGE_VERSION], [$PACKAGE_VERSION])
AC_CONFIG_SRCDIR([Reductions.h])

# Save the user-provided flags
# NOTE: This must be done _before_ the Charm scripts are imported
#       as they provide their own values for these flags.
AC_SUBST([USER_CPPFLAGS], $CPPFLAGS)
AC_SUBST([USER_CFLAGS], $CFLAGS)
AC_SUBST([USER_CXXFLAGS], $CXXFLAGS)
AC_SUBST([USER_LDFLAGS], $LDFLAGS)

if test "x$STRUCT_DIR" = "x"; then
	STRUCT_DIR=$srcdir/../utility/structures
fi
AC_SUBST([STRUCT_DIR])

AC_CONFIG_HEADER([config.h $STRUCT_DIR/config.h])

AC_ARG_VAR([CHARMC], "Charm compiler")
# Checks for programs.
AC_PATH_PROG([CHARMC], [charmc], [no], [$CHARM_DIR/bin:$PATH:../charm/bin:../../charm/bin])

if test "$CHARMC" = "no" ; then
   AC_MSG_WARN([Cannnot locate charmc])
   AC_MSG_WARN([Try setting your CHARM_DIR environment variable to point at the charm source directory])
   exit
fi

# Make sure git is available
AC_CHECK_PROG(HAVE_GIT,[git],[yes],[no])
test "$HAVE_GIT" == "no" && AC_MSG_ERROR([git not found])

# 7.0.1: the domain decomposition particle exchange uses the zero-copy
# post API (CkMatchBuffer/CkPostBuffer).
MINIMUM_CHARM_VERSION=70001
if test $($CHARMC -V | awk '{print $3}') -lt $MINIMUM_CHARM_VERSION; then
	AC_MSG_ERROR([[At least Charm++ $MINIMUM_CHARM_VERSION is required]])
fi

CHARM_PATH=${CHARMC%/bin/charmc}
CONV_CONFIG=${CHARM_PATH}/tmp/conv-config.sh
CHARMINC=${CHARM_PATH}/include
AC_SUBST([CHARM_PATH])
. ${CONV_CONFIG}
CXX=${CMK_SEQ_CXX}
CC=${CMK_SEQ_CC}
LD=${CMK_SEQ_LD}
LDXX=${CMK_SEQ_LDXX}
AC_SUBST([AR], [${CMK_AR}])
CPPFLAGS="$CPPFLAGS -I.."
AC_CHECK_FILE(../libs, [LDFLAGS="$LDFLAGS -L../libs"])
AC_SUBST([CMK_SMP], [${CMK_SMP}])
AC_PROG_CXX($CHARMC)

# Checks for header files.
AC_HEADER_STDC
AC_CHECK_HEADERS([sys/bittypes.h endian.h limits.h malloc.h stddef.h stdint.h stdlib.h string.h sys/param.h unistd.h values.h])
AC_CHECK_HEADER(netinet/in.h,,[MISSING_NETINET=yes])
if test "${MISSING_NETINET}" = "yes" ; then
   CPPFLAGS="$CPPFLAGS -I/usr/include"
fi

AC_CHECK_HEADERS([rpc/types.h])
AC_CHECK_HEADER([tirpc/netconfig.h],[HAVE_TIRPC=yes])
AC_CHECK_HEADER([rpc/xdr.h],,[MISSING_XDR=yes],
[#ifdef HAVE_RPC_TYPES_H
#include <rpc/types.h>
#endif
])
if test "${MISSING_XDR}" = "yes" -a "${HAVE_TIRPC}" = yes; then
   echo "XDR missing but TIRPC installed"
   CPPFLAGS="$CPPFLAGS -I/usr/include/tirpc"
   AC_SEARCH_LIBS([xdr_float], [xdr tirpc], [MISSING_XDR=no], [MISSING_XDR=yes])
else
   AC_SEARCH_LIBS([xdr_float], [xdr],,[MISSING_XDR=yes])
fi
if test "${MISSING_XDR}" = "yes" ; then
   echo "XDR missing, attempting to use xdr with package"
   if test -d $STRUCT_DIR/../xdr ; then
        ln -s $STRUCT_DIR/../xdr ./rpc
        (cd $STRUCT_DIR; ln -s ../xdr ./rpc)
        (cd $STRUCT_DIR/../xdr; make)
   else
	echo "Try downloading the xdr package and place it in the parent directory."
	echo "And do a make in ../xdr"
	exit
   fi
   CPPFLAGS="$CPPFLAGS -I."
   LDFLAGS="$LDFLAGS -L$STRUCT_DIR/../xdr"
fi

# Compiler-specific options
m4_include([compiler.ac])

# Require C++17
COMPILER_FLAG_REQUIRE([-std=c++17],[ChaNGa requires full C++17 support])

# Require dependency-generation flags
COMPILER_FLAG_REQUIRE([-MMD -MP -MF .dummy],[ChaNGa requires the dependency-generation flags '-MMD -MP -MF'])
rm -f .dummy

# Set compiler type
COMPILER_CHECK_VENDOR([g++],[GNU_COMPILER])
COMPILER_CHECK_VENDOR([intel],[INTEL_COMPILER])
COMPILER_CHECK_VENDOR([clang],[CLANG_COMPILER])

# Check if optimized debug builds are supported
# Only gcc supports -Og, currently
if test x"$GNU_COMPILER" = x"yes"; then
	OPT_DEBUG=-Og
else
	OPT_DEBUG=-O0
fi
AC_SUBST([OPT_DEBUG])

# @synopsis ARG_ENABLE(name, description, flag_var, val_if_enabled, default_val)
# @summary Wrapper around AC_ARG_ENABLE that does extra checking and automatic exporting
AC_DEFUN([ARG_ENABLE],
[dnl
	AC_ARG_ENABLE([$1], [AS_HELP_STRING([--enable-$1], [$2])],
	[case "$enableval" in
		  yes | no ) val=$enableval;;
		  *) AC_MSG_ERROR([invalid argument for '--enable-$1': $enableval]);;
	 esac],
	[val=$5])
	if test x$val = xyes; then $3=$4; else $3=""; fi
	AC_SUBST([$3])
])

# --- Deprecated flags ---
# The SIMD width (SimdUtils.h) follows the compiler target, e.g.
# CXXFLAGS=-march=native; these options are accepted and ignored.
ARG_ENABLE([sse2], [DEPRECATED, ignored], [flag_sse_deprecated], [sse2], [no])
ARG_ENABLE([avx], [DEPRECATED, ignored], [flag_avx_deprecated], [avx], [no])
AC_ARG_ENABLE([arch], [AS_HELP_STRING([--enable-arch], [DEPRECATED, ignored: the SIMD width follows the compiler target, e.g. CXXFLAGS=-march=native])],
			  [arch=$enableval], [arch=none])
if test x$arch != xnone -o x$flag_sse_deprecated != x -o x$flag_avx_deprecated != x; then
	AC_MSG_WARN([--enable-arch, --enable-sse2 and --enable-avx are ignored: the SIMD width follows the compiler target, e.g. CXXFLAGS=-march=native])
fi
# -----------------------

# -----------------------------------------------------------------------------
# ---- Gravity Options --------------------------------------------------------
# -----------------------------------------------------------------------------

# Use single-precision for gravity calculations
ARG_ENABLE([float], [use single-precision gravity calculations], [FLAG_FLOAT], [-DCOSMO_FLOAT], [no])

# Hexadecapole expansion for gravity
ARG_ENABLE([hexadecapole], [hexadecapole expansions in gravity], [HEXADECAPOLE], [-DHEXADECAPOLE], [yes])

# physical softening in comoving coordinates
ARG_ENABLE([changesoft], [physical softening], [FLAG_CHANGESOFT], [-DCHANGESOFT], [yes])

# collision detection
ARG_ENABLE([collision], [collision detection], [FLAG_COLLISION], [-DCOLLISION], [no])

# 128 bit keys:
ARG_ENABLE([bigkeys], [128 bit hash keys], [FLAG_BIGKEYS], [-DBIGKEYS], [no])

# Tree-node cache: charm's process-shared CkTreeCacheManager (SMP node
# cache) or the per-PE CkCacheManager. Default: the SMP cache when this
# charm build provides CkTreeCache.h.
AC_ARG_ENABLE([smpcache], [AS_HELP_STRING([--enable-smpcache],
	[process-shared SMP tree-node cache (charm CkTreeCacheManager); default yes if the charm build has CkTreeCache.h])],
	[case "$enableval" in
		  yes | no ) smpcache=$enableval;;
		  *) AC_MSG_ERROR([invalid argument for '--enable-smpcache': $enableval]);;
	 esac],
	[if test -f "$CHARMINC/CkTreeCache.h"; then smpcache=yes; else
	   smpcache=no
	   AC_MSG_NOTICE([$CHARMINC/CkTreeCache.h not found: tree nodes use CkCacheManager (--enable-smpcache=no)])
	 fi])
if test x$smpcache = xyes; then
	if test ! -f "$CHARMINC/CkTreeCache.h"; then
		AC_MSG_ERROR([--enable-smpcache=yes needs $CHARMINC/CkTreeCache.h (charm branch with CkTreeCacheManager)])
	fi
	FLAG_SMPCACHE=-DCHANGA_SMPCACHE=1
else
	FLAG_SMPCACHE=""
fi
AC_SUBST([FLAG_SMPCACHE])

# DTADJUST
ARG_ENABLE([dtadjust], [emergency timestep adjust], [FLAG_DTADJUST], [-DDTADJUST], [yes])

# Interaction list version
AC_ARG_ENABLE([interlist],
	[AS_HELP_STRING([--enable-interlist], [interaction list version])],
	[interlist=$enableval], [interlist=2])
case $interlist in
	0|1|2) FLAG_INTERLIST="-DINTERLIST_VER=$interlist";;
	*  ) AC_MSG_ERROR([invalid argument for '--enable-interlist': $interlist]);;
esac
AC_SUBST([FLAG_INTERLIST])

# Tree building
AC_ARG_ENABLE([tree-build],
	[AS_HELP_STRING([--enable-tree-build], [tree building (merge-remote,split-phase)])],
	[tree_build=$enableval], [tree_build=merge-remote])
case $tree_build in
	# merges remote requests before sending; local trees built after requests sent
	merge-remote ) FLAG_TREE_BUILD="-DMERGE_REMOTE_REQUESTS";;
	# no merging of remote requests on PE; local trees built after requests sent
	split-phase  ) FLAG_TREE_BUILD="-DSPLIT_PHASE_TREE_BUILD";;
	*            ) AC_MSG_ERROR([invalid argument for '--enable-tree-build': $tree_build]);;
esac
AC_SUBST([FLAG_TREE_BUILD])

# -----------------------------------------------------------------------------
# ---- Gas Options ------------------------------------------------------------
# -----------------------------------------------------------------------------

# NSMOOTHINNER smoothing adjustment
ARG_ENABLE([nsmoothinner], [nsmoothinner feedback], [FLAG_NSMOOTHINNER], [-DNSMOOTHINNER], [no])

# Gas particle splitting
ARG_ENABLE([splitgas], [gas particle splitting], [FLAG_SPLITGAS], [-DSPLITGAS], [no])

# Select SPH interpolation kernel
# --- Deprecated flags ---
ARG_ENABLE([wendland], [DEPRECATED. Use --enable-sph-kernel=wendland], [flag_sph_wendland_deprecated], [wendland], [none])
ARG_ENABLE([m6kernel], [DEPRECATED. Use --enable-sph-kernel=m6], [flag_sph_m6kernel_deprecated], [m6kernel], [none])
#------------------------
AC_ARG_ENABLE([sph_kernel], [AS_HELP_STRING([--enable-sph-kernel], [SPH interpolation kernel (optimized,m4,m6,wendland (C4),wendlandc2)])],
				[sph_kernel=$enableval], [sph_kernel=sph_none])
if test x$sph_kernel = xsph_none -a x$flag_sph_m6kernel_deprecated != x; then sph_kernel=$flag_sph_m6kernel_deprecated; fi
if test x$sph_kernel = xsph_none -a x$flag_sph_wendland_deprecated != x; then sph_kernel=$flag_sph_wendland_deprecated; fi
case $sph_kernel in
        sph_none|"optimized") FLAG_SPH_KERNEL="-DOPTIMIZEDKERNEL=1 -DM4KERNEL=0 -DWENDLAND=0 -DWENDLANDC2=0 -DM6KERNEL=0";;
	m4	     ) FLAG_SPH_KERNEL="-DOPTIMIZEDKERNEL=0 -DM4KERNEL=1 -DWENDLAND=0 -DWENDLANDC2=0 -DM6KERNEL=0";;
	m6           ) FLAG_SPH_KERNEL="-DOPTIMIZEDKERNEL=0 -DM4KERNEL=0 -DWENDLAND=0 -DWENDLANDC2=0 -DM6KERNEL=1";;
	wendland     ) FLAG_SPH_KERNEL="-DOPTIMIZEDKERNEL=0 -DM4KERNEL=0 -DWENDLAND=1 -DWENDLANDC2=0 -DM6KERNEL=0";;
	wendlandc2   ) FLAG_SPH_KERNEL="-DOPTIMIZEDKERNEL=0 -DM4KERNEL=0 -DWENDLAND=0 -DWENDLANDC2=1 -DM6KERNEL=0";;
	*            ) AC_MSG_ERROR([invalid argument for '--enable-sph-kernel': $sph_kernel]);;
esac
AC_SUBST([FLAG_SPH_KERNEL])

# Cooling
AC_ARG_ENABLE([cooling],
	[AS_HELP_STRING([--enable-cooling], [gas cooling (none,planet,cosmo,boley,metal,H2,grackle)])],
	[cooling=$enableval], [cooling=none])
case $cooling in
	no|none	) FLAG_COOLING="-DCOOLING_NONE";;
	planet	) FLAG_COOLING="-DCOOLING_PLANET";;
	cosmo	) FLAG_COOLING="-DCOOLING_COSMO";;
	boley   ) FLAG_COOLING="-DCOOLING_BOLEY";;
	metal   ) FLAG_COOLING="-DCOOLING_METAL";;
	H2      ) FLAG_COOLING="-DCOOLING_MOLECULARH";;
	grackle	) FLAG_COOLING="-DCOOLING_GRACKLE";;
	*		) AC_MSG_ERROR([invalid argument for '--enable-cooling': $cooling]);;
esac
AC_SUBST([FLAG_COOLING])

if test "$cooling" = "grackle" ; then
   ac_cv_libhdf5="yes"
   AC_CHECK_LIB([hdf5], [H5Fcreate], [], [ac_cv_libhdf5=no]) 
   if test $ac_cv_libhdf5 = "no" ; then
       AC_MSG_WARN([HDF5 library needed for Grackle, but not found]);
       AC_MSG_WARN([Try setting LDFLAGS environment with -L<hd5libdir>]);
       exit
   fi
   ac_cv_libgrackle="yes"
   AC_CHECK_HEADER(grackle.h, [], [],
[[
#define CONFIG_BFLOAT_8
]])
   if test "$ac_cv_header_grackle_h" == no
   then
       AC_MSG_WARN([grackle header needed for Grackle, but not found])
       AC_MSG_WARN([Try setting CPPFLAGS environment with -I <grackledir>])
       exit
   fi
   AC_CHECK_LIB([grackle], [initialize_chemistry_data], [], [ac_cv_libgrackle=no], [-lhdf5]) 
   if test $ac_cv_libgrackle = "no" ; then
       AC_MSG_WARN([grackle library needed for Grackle, but not found]);
       AC_MSG_WARN([Try setting LDFLAGS environment with -L<gracklelibdir>]);
       AC_MSG_WARN([Also remember to set LD_LIBRARY_PATH when running, if grackle and hdf5 are dynamic libraries]);
       exit
   fi
fi

# Stochastic IMF
AC_ARG_ENABLE([stoch], 
    [AS_HELP_STRING([--enable-stoch], [Enable stochastic IMF (12,24)])],
    [stoch=$enableval], [stoch=no])
case $stoch in
    no|none ) FLAG_STOCH="";;
    12      ) FLAG_STOCH="-DSTOCH12";;
    24      ) FLAG_STOCH="-DSTOCH24";;
    *       ) AC_MSG_ERROR([invalid argument for '--enable-stoch': $stoch]);;
esac
AC_SUBST([FLAG_STOCH])
 
# Velocity damping
ARG_ENABLE([damping], [velocity damping in glasses], [FLAG_DAMPING], [-DDAMPING], [no])

# BAROTROPICE
ARG_ENABLE([barotropic], [enable barotropic EOS for mhd collapse], [FLAG_BAROTROPIC], [-DBAROTROPIC], [no])

# ISOR
ARG_ENABLE([isor], [enable locally isothermal disk EOS (cs = dDiskHr R^-dDiskq)], [FLAG_ISOR], [-DISOR], [no])

# PUSH_GRAVITY
ARG_ENABLE([pushgravity], [enable push gravity], [FLAG_PUSHGRAVITY], [-DPUSH_GRAVITY], [no])

# Physical (Navier-Stokes) viscosity: yes = constant kinematic viscosities
# dPhysViscEta/dPhysViscXi, alpha = nu = dPhysViscEta c H around a GM = 1 point
# mass at the origin
AC_ARG_ENABLE([physvisc],
	[AS_HELP_STRING([--enable-physvisc], [physical viscosity (no, yes, alpha), default no])],
	[physvisc=$enableval], [physvisc=no])
case $physvisc in
	no	) FLAG_PHYSVISC="";;
	yes	) FLAG_PHYSVISC="-DPHYSVISC";;
	alpha	) FLAG_PHYSVISC="-DPHYSVISC -DPHYSALPHA";;
	*	) AC_MSG_ERROR([invalid argument for '--enable-physvisc': $physvisc]);;
esac
AC_SUBST([FLAG_PHYSVISC])

# RECONSTRUCTION
ARG_ENABLE([reconstruction], [enable reconstruction of velocities,internal energy, magnetic field for dissipation ], [FLAG_RECONSTRUCTION], [-DRECONSTRUCTION], [no])

# ISPH
ARG_ENABLE([isph], [enable linear exact gradient correction], [FLAG_ISPH], [-DISPH], [yes])

# CORRPARTITION
ARG_ENABLE([corrpartition], [enable volume partition correction], [FLAG_CORRPARTITION], [-DCORRPARTITION], [no])

# CORRPARTITION_AV: the AV and resistivity switch from the rate of change of
# the partition, built with CORRPARTITION unless disabled (off at run time with
# -valpha)
AC_ARG_ENABLE([corrpartitionav],
	[AS_HELP_STRING([--disable-corrpartitionav], [build --enable-corrpartition without the AV and resistivity switch (default: with it; -valpha turns it off at run time)])],
	[case "$enableval" in
		  yes | no ) corrpartitionav=$enableval;;
		  *) AC_MSG_ERROR([invalid argument for '--enable-corrpartitionav': $enableval]);;
	 esac],
	[corrpartitionav=yes])
if test x$corrpartitionav = xyes && test -n "$FLAG_CORRPARTITION"; then
	FLAG_CORRPARTITION_AV=-DCORRPARTITION_AV
else
	FLAG_CORRPARTITION_AV=""
fi
AC_SUBST([FLAG_CORRPARTITION_AV])

# MHD_ENERGYDEBUG: debug, the magnetic and psi energy that the divergence cleaning and the flux
# correction change ([EDebug] in the .log; E + EDebug is conserved without other losses)
ARG_ENABLE([energydebug], [debug: sum the magnetic and psi energy the divergence cleaning (static projection, psi damping) and the flux correction change in an [EDebug] column of the .log], [FLAG_ENERGYDEBUG], [-DMHD_ENERGYDEBUG], [no])

# CORRPARTITION_ENTROPY_CLEANING
ARG_ENABLE([corrpartitionentropycleaning], [enable volume partition entropy cleaning], [FLAG_CORRPARTITION_ENTROPY_CLEANING], [-DCORRPARTITION_ENTROPY_CLEANING], [no])

# DRIFTDENSITY
ARG_ENABLE([driftdensity], [drift gas densities with the continuity equation between density passes; star formation uses them instead of its own density pass; default yes, --disable-driftdensity restores the star formation density pass], [FLAG_DRIFTDENSITY], [-DDRIFTDENSITY], [yes])


# CHECKQUALITY
ARG_ENABLE([checkquality], [enable volume partition checking and zeroth order error checking], [FLAG_CHECKQUALITY], [-DCHECKQUALITY], [no])

# SPIN angular momentum conserving spin
ARG_ENABLE([spin], [enable SPIN], [FLAG_SPIN], [-DSPIN], [no])

# Ideal MHD
ARG_ENABLE([mhd], [enable MHD], [FLAG_MHD], [-DMHD], [no])

# MHD evolved magnetic variable: B, B/sqrt(rho) (= the Alfven velocity), or B/rho
AC_ARG_ENABLE([mhdbvar],
	[AS_HELP_STRING([--enable-mhdbvar], [MHD evolved variable (b, sqrtrho, rho), default sqrtrho])],
	[mhdbvar=$enableval], [mhdbvar=sqrtrho])
case $mhdbvar in
	b	) FLAG_MHD_BVAR="-DMHD_B_VAR=0";;
	sqrtrho	) FLAG_MHD_BVAR="-DMHD_B_VAR=1";;
	rho	) FLAG_MHD_BVAR="-DMHD_B_VAR=2";;
	*	) AC_MSG_ERROR([invalid argument for '--enable-mhdbvar': $mhdbvar]);;
esac
AC_SUBST([FLAG_MHD_BVAR])

# Ornstein-Uhlenbeck turbulence driving (Price & Federrath 2010)
ARG_ENABLE([turbdriving], [OU turbulence driving], [FLAG_TURBDRIVING], [-DOUTURBDRIVER], [no])

# diffusion (thermal and metal)
ARG_ENABLE([diffusion], [thermal and metal diffusion], [FLAG_DIFFUSION], [-DDIFFUSION], [yes])

# Limit supernova feedback
# By default this also enables DIFFHARMONIC
ARG_ENABLE([feedbacklimit], [limit diffusion of feedback energy], [FLAG_FEEDBACKDIFFLIMIT], [-DFEEDBACKDIFFLIMIT], [no])
if test x$FLAG_FEEDBACKDIFFLIMIT = x"-DFEEDBACKDIFFLIMIT"; then
	FLAG_DIFFHARMONIC="-DDIFFUSIONHARMONIC";
fi
AC_SUBST([FLAG_DIFFHARMONIC])

# SUPERBUBBLE FEEDBACK
ARG_ENABLE([superbubble], [superbubble feedback], [FLAG_SUPERBUBBLE], [-DSUPERBUBBLE], [no])
# DENSITYU: superbubble cooling at the energy-weighted density fDensityU where it is lower than the density (gasoline's -DDENSITYU)
ARG_ENABLE([densityu], [superbubble: cool at the energy-weighted (neighbour u) density where it is lower (gasoline's DENSITYU)], [FLAG_DENSITYU], [-DDENSITYU], [no])
if test "$FLAG_SUPERBUBBLE" = "-DSUPERBUBBLE" -a x"$FLAG_DIFFUSION" = x ; then
    AC_MSG_ERROR([SUPERBUBBLE requires diffusion.  Enable it with --enable-diffusion]);
fi
if test "$FLAG_SUPERBUBBLE" = "-DSUPERBUBBLE" -a "$FLAG_COOLING" = "-DCOOLING_NONE" ; then
    AC_MSG_ERROR([SUPERBUBBLE requires cooling.  Enable it with --enable-cooling]);
fi

# HYPCOND: the thermal conduction of SUPERBUBBLE as a relaxing heat flux
# (hyperbolic, Cattaneo) instead of a diffusion
ARG_ENABLE([hypcond], [hyperbolic thermal conduction (needs superbubble)], [FLAG_HYPCOND], [-DHYPCOND], [no])
if test "$FLAG_HYPCOND" = "-DHYPCOND" -a x"$FLAG_SUPERBUBBLE" = x ; then
    AC_MSG_ERROR([HYPCOND requires SUPERBUBBLE.  Enable it with --enable-superbubble]);
fi
 
# Dust self-shielding for column length calculation with molecular hydrogen
ARG_ENABLE([shieldsf], [Dust self-shielding star formation], [FLAG_SHIELDSF], [-DSHIELDSF], [no])
if test "$FLAG_SHIELDSF" = "-DSHIELDSF" -a "$FLAG_COOLING" != "-DCOOLING_MOLECULARH" ; then
    AC_MSG_WARN([SHIELDSF requires molecular hydrogen cooling.  Enable it with --enable-cooling=H2]);
fi

# Calculate artificial viscosity from Cullen & Dehnen 2010
ARG_ENABLE([cullenalpha], [Cullen Dehnen artificial viscosity], [FLAG_CULLENALPHA], [-DCULLENALPHA], [no])

# Use alternative calculation of viscosity term similar to Morris & Monahan (1997)
ARG_ENABLE([vsigvisc], [alternative Monahan artificial viscosity], [FLAG_VSIGVISC], [-DVSIGVISC], [yes])

# Geometric Density forces (Gasoline2 Wadsley+ 2017)
ARG_ENABLE([gdforce], [Geometric Density forces], [FLAG_GDFORCE], [-DGDFORCE], [yes])

# Jeans pressure floor based on gravitational softening
ARG_ENABLE([jeanssoft], [gravitational softening jeans floor], [FLAG_JEANSSOFTONLY], [-DJEANSSOFTONLY], [yes])

# SIDM interactions
ARG_ENABLE([sidminter], [SIDM interactions], [FLAG_SIDMINTERACT], [-DSIDMINTERACT], [no])

# Fuzzy dark matter: quantum pressure on dark particles
ARG_ENABLE([fdm], [fuzzy dark matter quantum pressure], [FLAG_FDM], [-DFDM], [no])
# FDM test-only outputs (.aqp, the FDM acceleration), needed by the testsuite
ARG_ENABLE([fdmdebug], [FDM test outputs (.aqp)], [FLAG_FDM_DEBUG], [-DFDM_DEBUG], [no])

# -----------------------------------------------------------------------------
# ---- Charm++ Options --------------------------------------------------------
# -----------------------------------------------------------------------------

# Default load balancer
ARG_ENABLE([default-lb], [default load balancer], [DEFAULT_LB], [MultistepLB_SFC_Dist], [yes])

# Enable projections
ARG_ENABLE([projections], [Charm++ projections], [PROJECTIONS], [yes], [no])
if test x$PROJECTIONS = xyes -a x$CMK_TRACE_ENABLED = x0; then
	AC_MSG_ERROR([You must enable tracing in Charm++ before using it in ChaNGa])
fi

# -----------------------------------------------------------------------------
# ---- Compiler Options -------------------------------------------------------
# -----------------------------------------------------------------------------

AC_ARG_ENABLE([opts], [AS_HELP_STRING([--enable-opts], [DEPRECATED - Do not use])], [], [])

# Sanitizers
AC_ARG_ENABLE([sanitizer],
	[AS_HELP_STRING([--enable-sanitizer], [LLVM sanitizers])],
	[sanitizer=$enableval], [sanitizer=no])
case $sanitizer in
	no|none) FLAG_SANITIZER=no;;
	yes    ) FLAG_SANITIZER=address;;  # default to the AddressSanitizer
	*      ) FLAG_SANITIZER=$sanitizer;;
esac
if test ! x$FLAG_SANITIZER = xno; then
	COMPILER_FLAG_REQUIRE([-fsanitize=$FLAG_SANITIZER],[$CXX does not support the $FLAG_SANITIZER sanitizer])
	COMPILER_FLAG_REQUIRE([-fno-omit-frame-pointer],[-fno-omit-frame-pointer is required when using the sanitizers])
fi
AC_SUBST([FLAG_SANITIZER])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_CONST
AC_C_INLINE
AC_TYPE_SIZE_T
AC_CHECK_TYPES([u_int64_t, u_quad_t, int64_t, quad_t, quad])

# Checks for library functions.
AC_FUNC_MALLOC
AC_FUNC_REALLOC
AC_CHECK_FUNCS([floor memset pow sqrt strchr])
AC_CHECK_LIB([xdr], [xdr_hyper])
AC_CHECK_FUNCS([xdr_hyper])

####################### CUDA #######################
m4_include([cuda.ac])
##################### END CUDA #####################

# GPU cooling: the cooling integration on the GPU (CUDACOOL)
ARG_ENABLE([gpucooling], [integrate metal, H2 or cosmo cooling on the GPU (needs --with-cuda)],
			[FLAG_GPUCOOLING], [-DCUDACOOL], [no])
if test -n "$FLAG_GPUCOOLING"; then
	if test x$ENABLE_CUDA != xyes; then
		AC_MSG_ERROR([--enable-gpucooling requires CUDA.  Enable it with --with-cuda])
	fi
	if test "$FLAG_COOLING" != "-DCOOLING_METAL" -a "$FLAG_COOLING" != "-DCOOLING_MOLECULARH" -a "$FLAG_COOLING" != "-DCOOLING_COSMO"; then
		AC_MSG_ERROR([--enable-gpucooling requires metal, H2 or cosmo cooling.  Enable it with --enable-cooling=metal, H2 or cosmo])
	fi
fi

AC_CONFIG_FILES([Makefile $STRUCT_DIR/Makefile])
AC_OUTPUT

echo "***************************************************************"
echo "Configuration Summary for AC_PACKAGE_NAME AC_PACKAGE_VERSION:"
echo
echo "    "Charm path "      " $CHARM_PATH
echo "    "Charm compiler"   " $CHARMC
echo "    "C++ compiler"     " $CXX
echo
echo "    "Gravity Flags "   " $HEXADECAPOLE $FLAG_FLOAT $FLAG_CHANGESOFT $FLAG_DTADJUST $FLAG_TREE_BUILD $FLAG_SIDMINTERACT $FLAG_FDM $FLAG_FDM_DEBUG
echo "    "SPH flags "       " $FLAG_SPH_KERNEL $FLAG_DAMPING $FLAG_COOLING $FLAG_DIFFUSION $FLAG_FEEDBACKDIFFLIMIT $FLAG_DIFFHARMONIC $FLAG_CULLENALPHA $FLAG_VSIGVISC $FLAG_GDFORCE $FLAG_JEANSSOFTONLY $FLAG_SUPERBUBBLE $FLAG_DENSITYU $FLAG_HYPCOND $FLAG_SPIN $FLAG_MHD $FLAG_MHD_BVAR $FLAG_TURBDRIVING $FLAG_RECONSTRUCTION $FLAG_PHYSVISC $FLAG_ISPH $FLAG_CORRPARTITION $FLAG_CORRPARTITION_AV $FLAG_ENERGYDEBUG $FLAG_CORRPARTITION_ENTROPY_CLEANING $FLAG_DRIFTDENSITY $FLAG_BAROTROPIC $FLAG_ISOR $FLAG_PUSHGRAVITY
echo "    "Misc Flags "      " projections=$PROJECTIONS $FLAG_BIGKEYS smpcache=$smpcache sanitizer=$FLAG_SANITIZER collision=$FLAG_COLLISION $FLAG_STOCH
echo "    "Load balancer "   " $DEFAULT_LB

if test x$ENABLE_CUDA = xyes; then
	echo
	echo " CUDA Options"
	echo " ------------------------------"
	echo "    "Toolkit directory" " $CUDA_DIR
	echo "    "nvcc path "        " $NVCC_PATH
	echo "    "Link libraries "   " $CUDA_LIBS
	echo "    "Compute level "    " $CUDA_LEVEL
	echo "    "Tree walk on GPU " " $FLAG_GPU_LOCAL_TREE_WALK
	echo "    "Cooling on GPU "   " $FLAG_GPUCOOLING
	
	
	if test ! x$FLAG_SANITIZER = xno; then
		echo
		echo !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		echo !
		echo ! You are using a sanitizer with CUDA. In order to avoid spurious errors,
		echo ! you will need to export the following before running ChaNGa
		echo !
		echo !"     " ASAN_OPTIONS=protect_shadow_gap=0:replace_intrin=0:detect_leaks=0
		echo !
		echo !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
	fi
fi

echo
