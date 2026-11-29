// Copyright (C) 2018 Chun Shen
#include "Nucleon.h"

#include "doctest.h"

TEST_CASE("Test constructor") {
    MCGlb::Nucleon test_nucleon;
    CHECK(test_nucleon.get_number_of_quarks() == 0);
}

TEST_CASE("Test constructors") {
    MCGlb::SpatialVec x = {1.0, 0.0, -2.0, 3.0};
    MCGlb::MomentumVec p = {5.0, 0.0, -4.0, 3.0};
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(0, 0., 1.0));
    MCGlb::Nucleon testParticle1(x, p, ran_gen_ptr);
    CHECK(testParticle1.get_x() == x);
    CHECK(testParticle1.get_p() == p);
    CHECK(testParticle1.get_mass() == 0.0);
}

TEST_CASE("Test copy") {
    MCGlb::SpatialVec x = {1.0, 0.0, -2.0, 3.0};
    MCGlb::MomentumVec p = {5.0, 0.0, -4.0, 3.0};
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(0, 0., 1.0));
    MCGlb::Nucleon testParticle1(x, p, ran_gen_ptr);
    auto testParticle2 = testParticle1;
    CHECK(testParticle2.get_x() == x);
    CHECK(testParticle2.get_p() == p);
    CHECK(testParticle2.get_mass() == 0.0);
}

TEST_CASE("Test set_wounded") {
    MCGlb::SpatialVec x = {1.0, 0.0, -2.0, 3.0};
    MCGlb::MomentumVec p = {5.0, 0.0, -4.0, 3.0};
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(0, 0., 1.0));
    MCGlb::Nucleon testParticle1(x, p, ran_gen_ptr);
    CHECK(testParticle1.is_wounded() == false);
    testParticle1.set_wounded(true);
    CHECK(testParticle1.is_wounded() == true);
}

TEST_CASE("Target parton selection requires an ordered rapidity gap") {
    MCGlb::Nucleon target;
    const auto add_parton = [&](double x, double rapidity) {
        auto parton = std::make_shared<MCGlb::Quark>(
            MCGlb::SpatialVec{0., x, 0., 0.}, 0.5);
        parton->set_rapidity(rapidity);
        target.push_back_quark(parton);
        return parton;
    };
    const auto reversed = add_parton(0., -1.);
    const auto equal = add_parton(0.1, -1.5);
    const auto close = add_parton(1., -2.);
    const auto far = add_parton(2., -3.);

    CHECK(target.get_a_close_valence_quark(0., 0., -1.5) == close);
    CHECK(target.get_a_close_valence_quark(0., 0., -1.5) == far);
    CHECK(target.get_a_close_valence_quark(0., 0., -3.) == nullptr);
    CHECK(reversed->get_number_of_connections() == 0);
    CHECK(equal->get_number_of_connections() == 0);
    CHECK(close->get_number_of_connections() == 1);
    CHECK(far->get_number_of_connections() == 1);
}
