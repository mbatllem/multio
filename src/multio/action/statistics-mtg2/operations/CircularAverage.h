#pragma once

#include <cmath>

#include "multio/LibMultio.h"
#include "multio/action/statistics-mtg2/operations/OperationWithData.h"

namespace multio::action::statistics_mtg2 {

// Circular (vector) mean of an angle given in degrees, e.g. a wave or wind direction.
//
// A plain average of angles is wrong whenever the values cross 0/360 (350 and 10
// average to 180 instead of 0). This operation keeps the running means of sin and
// cos of the angle and outputs atan2(mean(sin), mean(cos)) wrapped into [0, 360).
//
// The output is labelled as an ordinary average (operation() == "average"), so the
// param mapping (e.g. 140230 -> 141230), typeOfStatisticalProcessing and stattype
// are exactly those of "average"; only the arithmetic differs. Select it in a plan
// with `operations: [circularaverage]`.
//
// Restarts are not supported (two running arrays would need to be saved): dump/load
// throw NotImplemented, like stddev. Statistics restarts are off unless
// write-restart/read-restart are set.
template <typename T, typename = std::enable_if_t<std::is_floating_point_v<T>>>
class CircularAverage final : public OperationWithData<T> {
public:
    using OperationWithData<T>::name_;
    using OperationWithData<T>::logHeader_;
    using OperationWithData<T>::values_;  // running mean of sin(angle)
    using OperationWithData<T>::win_;
    using OperationWithData<T>::checkSize;

    CircularAverage(const std::string& name, long sz, const OperationWindow& win, const StatisticsConfiguration& cfg) :
        OperationWithData<T>{name, "average", sz, true, win, cfg}, cos_(values_.size(), 0.0) {}

    CircularAverage(const std::string& name, const OperationWindow& win, std::shared_ptr<StatisticsIO>& IOmanager,
                    const StatisticsOptions& opt) :
        OperationWithData<T>{name, "average", false, win, IOmanager, opt} {
        throw eckit::NotImplemented("circularaverage does not support statistics restarts", Here());
    }

    // A circular mean cannot be composed from shorter-period means
    bool isComposable() const override { return false; }
    bool supportsSH() const override { return false; }

    void updateWindow(const void* data, long sz, const message::Message& msg,
                      const StatisticsConfiguration& cfg) override {
        std::fill(values_.begin(), values_.end(), 0.0);
        std::fill(cos_.begin(), cos_.end(), 0.0);
    }

    void dump(std::shared_ptr<StatisticsIO>&, const StatisticsOptions&) const override {
        throw eckit::NotImplemented("circularaverage does not support statistics restarts", Here());
    }

    void load(std::shared_ptr<StatisticsIO>&, const StatisticsOptions&) override {
        throw eckit::NotImplemented("circularaverage does not support statistics restarts", Here());
    }

    void compute(eckit::Buffer& buf, const StatisticsConfiguration& cfg) override {
        LOG_DEBUG_LIB(LibMultio) << logHeader_ << ".compute().count=" << win_.count() << std::endl;
        auto out = static_cast<T*>(buf.data());
        const double m = cfg.missingValue();
        const bool thresh = cfg.bitmapPresent() && cfg.options().valueCountThreshold().has_value();
        const long t = thresh ? cfg.options().valueCountThreshold().value() : 0;
        for (size_t i = 0; i < values_.size(); ++i) {
            if (cfg.bitmapPresent() && (values_[i] == m || (thresh && win_.counts()[i] < t))) {
                out[i] = static_cast<T>(m);
                continue;
            }
            out[i] = static_cast<T>(toDegrees0To360(values_[i], cos_[i]));
        }
    }

    void updateData(const void* data, long sz, const StatisticsConfiguration& cfg) override {
        checkSize(sz, cfg);
        LOG_DEBUG_LIB(LibMultio) << logHeader_ << ".update().count=" << win_.count() << std::endl;
        const T* val = static_cast<const T*>(data);
        if (!cfg.bitmapPresent()) {
            updateWithoutMissing(val);
        }
        else if (!cfg.options().valueCountThreshold()) {
            updateWithMissing(val, cfg.missingValue());
        }
        else {
            updateWithMissingAndCounters(val, cfg.missingValue());
        }
    }

private:
    static constexpr double deg2rad_ = M_PI / 180.0;

    static double toDegrees0To360(double s, double c) {
        double a = std::atan2(s, c) / deg2rad_;
        return a < 0.0 ? a + 360.0 : (a >= 360.0 ? a - 360.0 : a);
    }

    // Running-mean update, same weighting as Average: new = old * (n-1)/n + x/n
    void accumulate(size_t i, double angleDeg, long n) {
        const double c2 = 1.0 / static_cast<double>(n);
        const double c1 = static_cast<double>(n - 1) * c2;
        const double r = angleDeg * deg2rad_;
        values_[i] = static_cast<T>(values_[i] * c1 + std::sin(r) * c2);
        cos_[i] = static_cast<T>(cos_[i] * c1 + std::cos(r) * c2);
    }

    void updateWithoutMissing(const T* val) {
        const long n = win_.count();
        for (size_t i = 0; i < values_.size(); ++i) {
            accumulate(i, val[i], n);
        }
    }

    // Like Average: once a point is missing in the window it stays missing
    void updateWithMissing(const T* val, double m) {
        const long n = win_.count();
        for (size_t i = 0; i < values_.size(); ++i) {
            if (values_[i] == m || val[i] == m) {
                values_[i] = static_cast<T>(m);
                continue;
            }
            accumulate(i, val[i], n);
        }
    }

    // Like Average with value-count-threshold: skip missing samples, per-point counts
    void updateWithMissingAndCounters(const T* val, double m) {
        win_.updateCounts(val, values_.size(), m);
        const std::vector<long>& counts = win_.counts();
        for (size_t i = 0; i < values_.size(); ++i) {
            if (val[i] == m) {
                continue;
            }
            accumulate(i, val[i], counts[i]);
        }
    }

    void print(std::ostream& os) const override { os << logHeader_; }

    std::vector<T> cos_;  // running mean of cos(angle)
};

}  // namespace multio::action::statistics_mtg2
