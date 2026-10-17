#pragma once

#include <vector>

#include <glm/glm.hpp>

#include "ecs/PropertyReflection.h"

namespace rigkit {
namespace trace {

/** @brief How freeform spans store handles after classify rejects a primitive. */
enum class HandleMode : int { Free = 0, CollinearSmooth = 1, AxisStraight = 2 };

/**
 * @brief Filter-then-plate bag for `trace::runStack`.
 * @details Default path flood-selects similar Lab colours, then outlines
 * each ink with Potrace. Field is a full draw rect. Classify (square /
 * circle / stroke) is opt-in. Curve fit is last, only for leftovers.
 */
struct TraceSettings {
	int inkCount = 5;
	int workDim = 0;
	int posterizeLevels = 4;
	bool hueDetect = true;
	int hueBins = 4;
	float satFloor = 0.14f;
	/** @brief + close (expand then extract). - open (extract then expand). */
	int selectFitPx = 0;
	/** @brief Parked inks (Lab-matched) are not outlined. Filled by the session. */
	int skipInkCount = 0;
	glm::vec4 skipInk[8]{};
	float blurRadius = 0.f;
	bool invert = false;
	bool keepBackground = true;
	bool dropBackground = false;
	bool completeUnder = false;
	bool hatchAsFill = true;
	bool preferStroke = false;
	/** @brief Promote islands to Line / Rect / Ellipse / ... Off = faithful Paths. */
	bool classifyShapes = false;
	/** @brief Potrace turdsize: drop speckles up to this many work pixels. */
	int turdsize = 2;
	/** @brief 0 = polygon corners only. 1.34 = all curves. */
	float alphamax = 1.f;
	bool opticurve = true;
	float opttolerance = 0.2f;
	bool traceHoles = true;
	/** @brief Flatten Potrace cubics to LineTo. Off keeps Beziers. */
	bool outputPolylines = false;
	/** @brief Flatten tolerance in mm when `outputPolylines` is on. */
	float curveResolution = 0.5f;
	float despeckleArea = 12.f;
	float simplifyTolerance = 1.4f;
	float squareFill = 0.82f;
	float squareAspect = 0.82f;
	float axisSnapDeg = 8.f;
	float circleRoundness = 0.78f;
	float fitError = 1.4f;
	float cornerAngleDeg = 28.f;
	float contactTolMm = 0.f;
	int handleMode = static_cast<int>(HandleMode::CollinearSmooth);

	static constexpr const char* kHandleNames[] = {"Free", "Collinear smooth", "Axis straight"};

	std::vector<sProp> GetProperties() {
		return {{0, "Count", EPT_INT, &inkCount},
				{1, "Work Size (0=native)", EPT_INT, &workDim},
				{2, "Posterize Levels", EPT_INT, &posterizeLevels},
				{3, "Hue Detect", EPT_BOOL, &hueDetect},
				{4, "Hue Bins", EPT_INT, &hueBins},
				{5, "Precision", EPT_FLOAT, &satFloor},
				{6, "Fit (px)", EPT_INT, &selectFitPx},
				{7, "Blur", EPT_FLOAT, &blurRadius},
				{8, "Invert", EPT_BOOL, &invert},
				{9, "Keep Background", EPT_BOOL, &keepBackground},
				{10, "Complete Under", EPT_BOOL, &completeUnder},
				{11, "Hatch As Fill", EPT_BOOL, &hatchAsFill},
				{12, "Prefer Stroke", EPT_BOOL, &preferStroke},
				{13, "Classify Shapes", EPT_BOOL, &classifyShapes},
				{14, "Turdsize", EPT_INT, &turdsize},
				{15, "Alphamax", EPT_FLOAT, &alphamax},
				{16, "Opticurve", EPT_BOOL, &opticurve},
				{17, "Opttolerance", EPT_FLOAT, &opttolerance},
				{18, "Trace Holes", EPT_BOOL, &traceHoles},
				{19, "Polylines", EPT_BOOL, &outputPolylines},
				{20, "Curve Res (mm)", EPT_FLOAT, &curveResolution},
				{21, "Despeckle (px^2)", EPT_FLOAT, &despeckleArea},
				{22, "Simplify (px)", EPT_FLOAT, &simplifyTolerance},
				{23, "Square Fill", EPT_FLOAT, &squareFill},
				{24, "Square Aspect", EPT_FLOAT, &squareAspect},
				{25, "Axis Snap (deg)", EPT_FLOAT, &axisSnapDeg},
				{26, "Circle Roundness", EPT_FLOAT, &circleRoundness},
				{27, "Fit Error (px)", EPT_FLOAT, &fitError},
				{28, "Corner Angle", EPT_FLOAT, &cornerAngleDeg},
				{29, "Handles", EPT_ENUM, &handleMode, kHandleNames, 3},
				{30, "Contact Tol (mm)", EPT_FLOAT, &contactTolMm}};
	}
};

} // namespace trace
} // namespace rigkit
