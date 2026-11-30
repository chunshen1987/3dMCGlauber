// Copyright @ Chun Shen 2018

#include "Random.h"

namespace RandomUtil {

Random::Random(int seed, double min, double max)
    : rand_uniform_dist_(min, max),
      rand_normal_dist_(0., 1.),
      rand_gamma_dist_(1.0, 1.0) {
    seed_ = seed;
    Gamma_beta_ = 1.0;
    if (seed == -1) {
        std::random_device ran_dev;
        seed_ = ran_dev();
    }
    ran_generator_ = std::shared_ptr<std::mt19937>(new std::mt19937(seed_));
}

Random::Random(int seed, int min, int max) : rand_int_uniform_dist_(min, max) {
    seed_ = seed;
    if (seed == -1) {
        std::random_device ran_dev;
        seed_ = ran_dev();
    }
    ran_generator_ = std::unique_ptr<std::mt19937>(new std::mt19937(seed_));
}

Random::Random(int seed, double min, double max, double Gamma_beta)
    : rand_uniform_dist_(min, max),
      rand_normal_dist_(0., 1.),
      rand_gamma_dist_(Gamma_beta, Gamma_beta) {
    seed_ = seed;
    Gamma_beta_ = Gamma_beta;
    if (seed == -1) {
        std::random_device ran_dev;
        seed_ = ran_dev();
    }
    ran_generator_ = std::unique_ptr<std::mt19937>(new std::mt19937(seed_));
}

Random::Random(const Random &parent, unsigned int stream)
    : seed_(parent.seed_),
      Gamma_beta_(parent.Gamma_beta_),
      ran_generator_(std::make_shared<std::mt19937>()),
      rand_uniform_dist_(parent.rand_uniform_dist_),
      rand_int_uniform_dist_(parent.rand_int_uniform_dist_),
      rand_normal_dist_(parent.rand_normal_dist_),
      rand_gamma_dist_(parent.rand_gamma_dist_) {
    set_stream(stream);
}

void Random::set_stream(unsigned int stream) {
    std::seed_seq sequence {seed_, stream};
    ran_generator_->seed(sequence);
    // the normal and gamma distributions can hold a number from earlier draws
    rand_uniform_dist_.reset();
    rand_int_uniform_dist_.reset();
    rand_normal_dist_.reset();
    rand_gamma_dist_.reset();
}

}  // namespace RandomUtil
