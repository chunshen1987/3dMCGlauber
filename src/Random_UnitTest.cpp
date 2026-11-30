// Copyright (C) 2018 Chun Shen
#include "Random.h"

#include "doctest.h"

TEST_CASE("Test fixed random seed") {
    RandomUtil::Random ran_test1(1, 0., 1.);
    RandomUtil::Random ran_test2(1, 0., 1.);
    CHECK(ran_test1.get_seed() == 1);
    for (int i = 0; i < 10; i++)
        CHECK(ran_test1.rand_uniform() == ran_test2.rand_uniform());
}

TEST_CASE("Test device random seed") {
    RandomUtil::Random ran_test1(-1, 0., 1.);
    RandomUtil::Random ran_test2(-1, 0., 1.);
    CHECK(ran_test1.get_seed() != ran_test2.get_seed());
    for (int i = 0; i < 10; i++)
        CHECK(ran_test1.rand_uniform() != ran_test2.rand_uniform());
}

TEST_CASE("Test random number streams") {
    RandomUtil::Random parent(1, 0., 1., 1.);
    RandomUtil::Random reference(1, 0., 1., 1.);
    RandomUtil::Random stream3(parent, 3);
    RandomUtil::Random stream4(parent, 4);
    CHECK(stream3.get_seed() == parent.get_seed());

    const double first_normal = stream3.rand_normal(0., 1.);
    const double first_gamma = stream3.rand_gamma_dis();
    CHECK(first_normal != stream4.rand_normal(0., 1.));
    // making and using a stream does not change its parent
    for (int i = 0; i < 10; i++)
        CHECK(parent.rand_uniform() == reference.rand_uniform());

    // a stream restarts without any memory of earlier draws
    for (int ndraw = 1; ndraw < 4; ndraw++) {
        for (int i = 0; i < ndraw; i++) stream4.rand_normal(0., 1.);
        stream4.set_stream(3);
        CHECK(stream4.rand_normal(0., 1.) == first_normal);
        CHECK(stream4.rand_gamma_dis() == first_gamma);
    }
}

TEST_CASE("Test random number range") {
    RandomUtil::Random ran_test1(-1, 1., 2.);
    for (int i = 0; i < 10; i++) CHECK(ran_test1.rand_uniform() >= 1.);
}
