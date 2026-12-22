/**
 * @file
 * @brief Raster-to-path trace: ink plates, Potrace outlines, optional classify.
 */
#pragma once

#include "CPaths.h"
#include "CWorkingRaster.h"
#include "Raster.h"
#include "TraceSettings.h"
#include "TraceStack.h"

#include <entt/entt.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace rigkit {
class Progress;
class MEcs;
namespace trace {

/**
 * @brief Work raster size after optional `workDim` downsample.
 * @param workDim 0 = native. Else max edge in pixels.
 */
void plannedWorkSize(int srcW, int srcH, int workDim, int& outW, int& outH);

/**
 * @brief One flood-select pass without outline. For colour chips and mask preview.
 */
struct TraceSample {
	int w = 0;
	int h = 0;
	float drawX = 0.f;
	float drawY = 0.f;
	float drawW = 0.f;
	float drawH = 0.f;
	std::vector<uint8_t> labels;
	std::vector<glm::vec4> colors;
	std::vector<uint8_t> included;

	bool empty() const {
		return w < 1 || h < 1 || colors.empty() || labels.size() < static_cast<size_t>(w * h);
	}
};

/**
 * @brief Cluster inks only (no Potrace). Work size follows `settings.workDim`.
 * @return Colour count. 0 if the raster is empty.
 */
int sampleInks(const rigkit::pixel::Raster& src, const TraceSettings& settings, TraceSample& out,
			   float drawX = 0.f, float drawY = 0.f, float drawW = 0.f, float drawH = 0.f);

/**
 * @brief Grow or shrink a binary mask. Negative fit skips blobs whose min
 * side is at most `2 * |fit|` so 3x3 islands survive extract-4.
 */
void fitSelectionMask(std::vector<uint8_t>& fg, int w, int h, int fitPx);

/**
 * @brief Magic-wand select: flood one similar-colour region around a seed.
 * @details Seed is in document units inside the draw rect (same mapping as
 * `run`). Flood is 4-connected on the work image; @p tolerance 0 (exact) to
 * 1 (everything) scales the accepted RGB distance. A transparent seed floods
 * the transparent region instead. The region outlines like a trace plate -
 * `settings.classifyShapes` picks classify vs faithful outline.
 * @param outColor Mean colour of the selected pixels (alpha 0 on a
 * transparent seed).
 * @return false when the seed misses the raster or the region despeckles away.
 */
bool wand(const rigkit::pixel::Raster& src, const TraceSettings& settings, float seedX, float seedY,
		  float tolerance, TraceShape& outShape, glm::vec4& outColor, float drawX = 0.f,
		  float drawY = 0.f, float drawW = 0.f, float drawH = 0.f);

/**
 * @brief Trace a colour raster to a back-to-front ink stack.
 * @param reserved Locked plates to keep. Unlocked plates are rebuilt. Null = full rebuild.
 * @return Plates written. 0 if cancelled via @p progress.
 */
int runStack(const rigkit::pixel::Raster& src, const TraceSettings& settings, TraceStack& out,
			 float drawX = 0.f, float drawY = 0.f, float drawW = 0.f, float drawH = 0.f,
			 Progress* progress = nullptr, const TraceStack* reserved = nullptr);

/**
 * @brief Flatten a stack into one `CPaths` bag (preview / old callers).
 * @details One path per shape. Same-ink shapes stay consecutive.
 */
int flattenStack(const TraceStack& stack, ecs::CPaths& out);

/**
 * @brief Mirror included plates into `CPlotLayer` + `CPaths` entities for scene bake.
 * @details Destroys any entities already listed in @p outLayers, then rebuilds one
 * entity per included plate. Paths are translated by @p originShift (typically
 * `{-drawX, -drawY}` so a `VectorSceneRenderer` bake spans `0..drawW` / `0..drawH`).
 * When @p skipField is true, field plates are omitted (preview-over-source mode).
 * @return Number of layer entities created.
 */
int buildPreviewScene(MEcs& ecs, std::vector<entt::entity>& outLayers, const TraceStack& stack,
					  const glm::vec2& originShift, bool skipField = false);

/**
 * @brief Trace a colour raster to classified `CPaths` (flattened stack).
 */
int run(const rigkit::pixel::Raster& src, const TraceSettings& settings, ecs::CPaths& out,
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
