/**
 * @file
 * @brief Raster-to-path trace: ink plates, classified shapes, flatten.
 */
#pragma once

#include "CPaths.h"
#include "CWorkingRaster.h"
#include "Raster.h"
#include "TraceSettings.h"
#include "TraceStack.h"

#include <string>

namespace rigkit {
class Progress;
namespace trace {

/**
 * @brief Work raster size after optional `workDim` downsample.
 * @param workDim 0 = native. Else max edge in pixels.
 */
void plannedWorkSize(int srcW, int srcH, int workDim, int& outW, int& outH);

/**
 * @brief Trace a colour raster to a back-to-front ink stack.
 * @param reserved Locked plates to keep. Unlocked plates are rebuilt. Null = full rebuild.
 * @return Plates written. 0 if cancelled via @p progress.
 */
int runStack(const rig::pixel::Raster& src, const TraceSettings& settings, TraceStack& out,
			 float drawX = 0.f, float drawY = 0.f, float drawW = 0.f, float drawH = 0.f,
			 Progress* progress = nullptr, const TraceStack* reserved = nullptr);

/**
 * @brief Flatten a stack into one `CPaths` bag (preview / old callers).
 * @details One path per shape. Same-ink shapes stay consecutive.
 */
int flattenStack(const TraceStack& stack, ecs::CPaths& out);

/**
 * @brief Trace a colour raster to classified `CPaths` (flattened stack).
 */
int run(const rig::pixel::Raster& src, const TraceSettings& settings, ecs::CPaths& out,
		float drawX = 0.f, float drawY = 0.f, float drawW = 0.f, float drawH = 0.f,
		Progress* progress = nullptr);

/**
 * @brief Greyscale entry when the host already discarded colour.
 */
int runGrey(const ecs::CWorkingRaster& src, const TraceSettings& settings, ecs::CPaths& out,
			Progress* progress = nullptr);

/** @brief Line / Rect / Ellipse / Polygon / Star / Arc / Ring / Capsule / Stroke / Path. */
const char* shapeKindName(ShapeKind kind);

/** @brief Regular / Triangle / Right triangle / Rhombus / Parallelogram / Trapezium / Kite. */
const char* polyFamilyName(PolyFamily family);

/** @brief Short ink name for a plate header or layer (Field, White, Red, ...). */
std::string plateInkName(const TracePlate& plate);

/**
 * @brief Front-most included plate that contains @p x, @p y (document units).
 * @return Plate index, or -1.
 */
int hitPlate(const TraceStack& stack, float x, float y);

/**
 * @brief Front-most included shape on @p plate at @p x, @p y (document units).
 * @return Shape index, or -1.
 */
int hitShape(const TracePlate& plate, float x, float y);

/**
 * @brief Force a shape to a kind and tidy neighbor geometry that already meets it.
 * @details If another shape already has a hole or cut whose edge is within
 * contact tolerance of this primitive, that cut becomes this shape. A stacked
 * mark on a plate underneath is completed, not punched. Locks the plate.
 * @param contactTolMm 0 = auto (3.5% of the larger plate diagonal, min 0.6 mm).
 * @return false if the plate is a field or the path cannot fit that kind.
 */
bool applyShapeKind(TraceStack& stack, int plate, int shape, ShapeKind kind,
					float cornerRadius = -1.f, bool square = false, float contactTolMm = 0.f);

/**
 * @brief Override a Rect corner radius and rebuild its path.
 * @param contactTolMm 0 = auto (3.5% of the larger plate diagonal, min 0.6 mm).
 */
bool setShapeCornerRadius(TraceStack& stack, int plate, int shape, float radius,
						  float contactTolMm = 0.f);

/**
 * @brief Fill a Line into a Rect, or a Stroke into a filled Path.
 * @details Locks the plate. Line uses the same OBB; Stroke offsets the
 * centerline by half width.
 */
bool expandShape(TraceStack& stack, int plate, int shape, float contactTolMm = 0.f);

} // namespace trace
} // namespace rigkit
