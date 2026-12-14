/**
 * @file
 * @brief Colour-separated ink stack after a trace. A plate is one ink; shapes
 * are the marks on that ink.
 */
#pragma once

#include <cstdint>
#include <vector>

#include <glm/glm.hpp>
#include "CPath.h"

namespace rigkit {
namespace trace {

/**
 * @brief Classified geometry of one mark. Lives on a plate, not as the plate.
 * @details Kinds follow RigWorks `rig.geometry.*`. Circle is Ellipse with
 * equal radii. Rounded is `cornerRadius` on Rect. n-gons are Polygon +
 * `sides`. Stroke / Capsule are host ribbon readings.
 */
enum class ShapeKind : int {
	Line = 0,
	Rect = 1,
	Ellipse = 2,
	Polygon = 3,
	Star = 4,
	Arc = 5,
	Ring = 6,
	Capsule = 7,
	Stroke = 8,
	Path = 9
};

/**
 * @brief How a Polygon is constrained. Regular uses `sides` only.
 */
enum class PolyFamily : int {
	Regular = 0,
	Triangle = 1,
	RightTriangle = 2,
	Rhombus = 3,
	Parallelogram = 4,
	Trapezium = 5,
	Kite = 6
};

/**
 * @brief One mark on an ink plate after classify.
 * @details A plate can hold many of these. Kind, path, and primitive
 * measures belong here. Holes ride on `path` with `evenOdd`. A fat-stroke
 * reading stores a centerline and `strokeWidth`.
 */
struct TraceShape {
	ShapeKind kind = ShapeKind::Path;
	PolyFamily family = PolyFamily::Regular;
	/** @brief Regular n-gon / star points. 0 when unused. */
	int sides = 0;
	glm::vec2 rectMin{0.f, 0.f};
	glm::vec2 rectMax{0.f, 0.f};
	glm::vec2 center{0.f, 0.f};
	/** @brief Ellipse rx / capsule / regular / star / ring outer. */
	float radius = 0.f;
	/** @brief Ellipse ry, star inner, ring inner. */
	float radius2 = 0.f;
	/** @brief Corner fillet. 0 = sharp. Rect with this set is a round rect. */
	float cornerRadius = 0.f;
	float rotation = 0.f;
	float startDeg = 0.f;
	float endDeg = 180.f;
	float strokeWidth = 0.f;
	ecs::CPath path;
	uint8_t evenOdd = 0;
	uint8_t stroked = 0;
	uint8_t pie = 0;
};

/**
 * @brief One printed ink: a single colour, back-to-front in the stack.
 * @details Transient. Field is a full draw-rect. Every island of this ink
 * is a shape; kinds may differ. Include-off parks the ink; lock keeps the
 * row on the next Trace.
 */
struct TracePlate {
	glm::vec4 color{0.f, 0.f, 0.f, 1.f};
	int z = 0;
	std::vector<TraceShape> shapes;
	int fillStyle = -1;
	bool isField = false;
	/** @brief Commit / preview this ink. Off = keep in the stack but skip paint. */
	bool included = true;
	/** @brief Next Trace keeps this row. Include-off parks the ink; leftover pixels retune. */
	bool locked = false;

	bool empty() const {
		for (const auto& shape : shapes) {
			if (!shape.path.empty()) {
				return false;
			}
		}
		return true;
	}
};

/**
 * @brief Layered trace result, sorted back (0) to front.
 */
struct TraceStack {
	std::vector<TracePlate> plates;

	void clear() { plates.clear(); }
	bool empty() const { return plates.empty(); }
};

} // namespace trace
} // namespace rigkit
