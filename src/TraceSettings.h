#pragma once

#include <vector>

#include "ecs/PropertyReflection.h"

namespace rigkit {
namespace trace {

/** @brief How freeform spans store handles after classify rejects a primitive. */
enum class HandleMode : int {
	Free = 0,
	CollinearSmooth = 1,
	AxisStraight = 2
};

/**
 * @brief Filter-then-plate bag for `trace::runStack`.
 * @details Default path flood-selects similar Lab colours, then outlines
 * each ink. Field is a full draw rect. Classify is per island. Curve fit
 * is last, only for leftovers.
 */
struct TraceSettings {
	int inkCount = 5;
	int workDim = 0;
	int posterizeLevels = 4;
	bool hueDetect = true;
	int hueBins = 4;
	float satFloor = 0.14f;
	float blurRadius = 0.f;
	bool invert = false;
	bool keepBackground = true;
	bool dropBackground = false;
	bool completeUnder = false;
	bool hatchAsFill = true;
	bool preferStroke = false;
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
		return {{0, "Ink Count", EPT_INT, &inkCount},
				{1, "Work Size (0=native)", EPT_INT, &workDim},
				{2, "Posterize Levels", EPT_INT, &posterizeLevels},
				{3, "Hue Detect", EPT_BOOL, &hueDetect},
				{4, "Hue Bins", EPT_INT, &hueBins},
				{5, "Sat Floor", EPT_FLOAT, &satFloor},
				{6, "Blur", EPT_FLOAT, &blurRadius},
				{7, "Invert", EPT_BOOL, &invert},
				{8, "Keep Background", EPT_BOOL, &keepBackground},
				{9, "Complete Under", EPT_BOOL, &completeUnder},
				{10, "Hatch As Fill", EPT_BOOL, &hatchAsFill},
				{11, "Prefer Stroke", EPT_BOOL, &preferStroke},
				{12, "Despeckle (px^2)", EPT_FLOAT, &despeckleArea},
				{13, "Simplify (px)", EPT_FLOAT, &simplifyTolerance},
				{14, "Square Fill", EPT_FLOAT, &squareFill},
				{15, "Square Aspect", EPT_FLOAT, &squareAspect},
				{16, "Axis Snap (deg)", EPT_FLOAT, &axisSnapDeg},
				{17, "Circle Roundness", EPT_FLOAT, &circleRoundness},
				{18, "Fit Error (px)", EPT_FLOAT, &fitError},
				{19, "Corner Angle", EPT_FLOAT, &cornerAngleDeg},
				{20, "Handles", EPT_ENUM, &handleMode, kHandleNames, 3},
				{21, "Contact Tol (mm)", EPT_FLOAT, &contactTolMm}};
	}
};

} // namespace trace
} // namespace rigkit
