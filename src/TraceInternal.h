/**
 * @file
 * @brief Internal cross-stage workspace and pipeline helpers for rigTrace.
 */
#pragma once

#include "TraceStack.h"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace rigkit {
namespace pixel {
struct Raster;
} // namespace pixel
} // namespace rigkit

namespace rigkit {
class Progress;
namespace trace {
struct TraceSettings;

namespace detail {

constexpr float kCircleK = 0.5522847498f;

struct Work {
	int w = 0;
	int h = 0;
	std::vector<uint8_t> rgba;
	float drawX = 0.f;
	float drawY = 0.f;
	float drawW = 0.f;
	float drawH = 0.f;

	glm::vec2 toMm(float px, float py) const {
		const float u = (w > 1) ? (px / static_cast<float>(w - 1)) : 0.f;
		const float v = (h > 1) ? (py / static_cast<float>(h - 1)) : 0.f;
		return {drawX + u * drawW, drawY + v * drawH};
	}

	glm::vec2 toPx(float mx, float my) const {
		const float u = (drawW > 1e-6f) ? (mx - drawX) / drawW : 0.f;
		const float v = (drawH > 1e-6f) ? (my - drawY) / drawH : 0.f;
		return {u * static_cast<float>(std::max(1, w - 1)),
				v * static_cast<float>(std::max(1, h - 1))};
	}

	const uint8_t* px(int x, int y) const {
		return rgba.data() + static_cast<size_t>((y * w + x) * 4);
	}
};

// TraceQuantize.cpp
Work makeWork(const rigkit::pixel::Raster& src, float drawX, float drawY, float drawW, float drawH,
			  int workDim, Progress* progress);
void boxBlur(Work& img, float radius);
void kmeansRgb(const Work& img, int k, std::vector<uint8_t>& labels,
			   std::vector<glm::vec4>& colors);
float floodLabTol(float satFloor);
bool labCloseCol(const glm::vec4& a, const glm::vec4& b, float tol2);
void collectLocked(const TraceStack* reserved, TraceStack& kept, std::vector<glm::vec4>& lockOff,
				   bool& haveLockedField);
void punchLockedOn(Work& img, const TraceStack& kept, float satFloor);
void mergeLockOffInks(std::vector<uint8_t>& labels, std::vector<glm::vec4>& colors,
					  const std::vector<glm::vec4>& lockOff, float satFloor);
void maskTransparentLabels(const Work& img, std::vector<uint8_t>& labels);
void floodSelectInks(const Work& img, int want, float satFloor, float speckle,
					 std::vector<uint8_t>& labels, std::vector<glm::vec4>& colors);
void speckleClean(std::vector<uint8_t>& labels, int w, int h);
int findField(const std::vector<uint8_t>& labels, int w, int h, int nLab);
bool inkParked(const TraceSettings& s, const glm::vec4& c);
bool labelEnclosed(const std::vector<uint8_t>& labels, int w, int h, int inner, int outer);

// TraceContour.cpp
std::vector<std::vector<glm::vec2>> marchingLoops(const std::vector<uint8_t>& fg, int w, int h);
float shoelace(const std::vector<glm::vec2>& pts);
float perimeter(const std::vector<glm::vec2>& pts);
void simplify(std::vector<glm::vec2>& pts, float tol);
bool loopInside(const std::vector<glm::vec2>& inner, const std::vector<glm::vec2>& outer);
bool pointInPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly);
glm::vec2 contourCentroid(const std::vector<glm::vec2>& pts);
void appendPath(ecs::CPath& dst, const ecs::CPath& src);
std::vector<ecs::CPath> splitSubpaths(const ecs::CPath& path);
bool hatchy(const std::vector<uint8_t>& raw, int w, int h, int lab);
void dilate(std::vector<uint8_t>& fg, int w, int h, int times);
void erode(std::vector<uint8_t>& fg, int w, int h, int times);
void fitMask(std::vector<uint8_t>& fg, int w, int h, int fitPx);
bool tryStroke(const std::vector<uint8_t>& fg, const std::vector<glm::vec2>& outer, int w, int h,
			   const TraceSettings& s, const Work& work, TraceShape& shape,
			   const std::vector<glm::vec2>* hole = nullptr);
void outlinePlatePotrace(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
						 TracePlate& plate);
bool potraceFgToShape(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
					  TraceShape& shape);
bool potraceExistingShape(TraceShape& shape);

// TraceClassify.cpp
ecs::CPath polyPath(const std::vector<glm::vec2>& mm);
std::vector<glm::vec2> loopToMm(const std::vector<glm::vec2>& loop, const Work& work);
ecs::CPath linePathMm(const glm::vec2& a, const glm::vec2& b);
ecs::CPath ellipsePathMm(const glm::vec2& c, float rx, float ry);
ecs::CPath regularPolyPathMm(const glm::vec2& c, float r, int sides, float rotDeg);
ecs::CPath starPathMm(const glm::vec2& c, float outer, float inner, int points, float rotDeg);
ecs::CPath ringPathMm(const glm::vec2& c, float outer, float inner);
ecs::CPath arcPathMm(const glm::vec2& c, float rx, float ry, float startDeg, float endDeg,
					 bool pie);
ecs::CPath circlePathMm(const glm::vec2& c, float r);
ecs::CPath stadiumPathMm(const glm::vec2& c, float halfAlong, float r, float ang);
ecs::CPath roundRectPathMm(const glm::vec2& mn, const glm::vec2& mx, float r);
bool minObb(const std::vector<glm::vec2>& loop, float& ang, glm::vec2& mn, glm::vec2& mx);
bool enclosingCircle(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r);
bool fitCircleLoop(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r);
bool applyCircularStrokeMm(TraceShape& shape, const std::vector<glm::vec2>& outer,
						   const std::vector<glm::vec2>& hole);
bool pointInRoundRect(const glm::vec2& q, const glm::vec2& mn, const glm::vec2& mx, float r);
float estimateCornerRadius(const std::vector<glm::vec2>& pts, const glm::vec2& mn,
						   const glm::vec2& mx, const std::vector<glm::vec2>* skipCorners);
void squareBounds(glm::vec2& mn, glm::vec2& mx);
bool isPrimitive(const TraceShape& shape);
void finishPlate(const std::vector<uint8_t>& fg, std::vector<std::vector<glm::vec2>> loops,
				 const TraceSettings& s, const Work& work, TracePlate& plate);

// TraceEdit.cpp
std::vector<std::vector<glm::vec2>> shapeContours(const TraceShape& shape);
bool pointInContours(const glm::vec2& p, const std::vector<std::vector<glm::vec2>>& contours,
					 bool evenOdd);
bool shapeContainsMm(const TraceShape& shape, const glm::vec2& q);
bool plateContainsMm(const TracePlate& plate, const glm::vec2& q);
void shapeBoundsMm(const TraceShape& shape, glm::vec2& mn, glm::vec2& mx);
glm::vec2 primitiveSeed(const TraceShape& shape);
void completeSharedBoundaries(TraceStack& stack, float contactMm);

// TraceStack.cpp
void reassignZ(TraceStack& st);

} // namespace detail
} // namespace trace
} // namespace rigkit
