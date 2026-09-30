#include <gsCore/gsTemplateTools.h>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBase.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBase.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMRiks.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMRiks.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMCrisfield.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMCrisfield.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMConsistentCrisfield.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMConsistentCrisfield.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLandscape.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLandscape.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMExploration.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMExploration.hpp>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBranching.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBranching.hpp>

namespace gismo
{
	
	enum struct gsStatus;
	template <class T> struct gsStructuralAnalysisOps;

	// gsALMBase<real_t>::branchPointDiagnostics uses gsALMBranching<real_t>, so the helpers are
	// instantiated first: an implicit instantiation before the explicit one drops the export attribute.
	CLASS_TEMPLATE_INST gsALMBorderedSolver<real_t>;
	CLASS_TEMPLATE_INST gsALMBranching<real_t>;
	CLASS_TEMPLATE_INST gsALMBase<real_t>;
	CLASS_TEMPLATE_INST gsALMLoadControl<real_t>;
	CLASS_TEMPLATE_INST gsALMRiks<real_t>;
	CLASS_TEMPLATE_INST gsALMCrisfield<real_t>;
	CLASS_TEMPLATE_INST gsALMConsistentCrisfield<real_t>;
	CLASS_TEMPLATE_INST gsALMLandscape<real_t>;
	CLASS_TEMPLATE_INST gsALMExploration<real_t>;
}
