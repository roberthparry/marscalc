/** @file numf_error_inverse_data.h
 * @brief Native-generated local inverse-error Taylor prefixes; regenerate with generate_numf_error_inverse.c.
 */
#if !defined(MARS_ERROR_INVERSE_GRID_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_ERROR_INVERSE_GRID_ACCESS immediately before this private header"
#endif

/** @brief Prefix offsets of the15 immutable dyadic-centre coefficient rows. */
static const unsigned short inverse_grid_offsets[16] = {0, 18, 37, 56, 76, 96, 117, 138, 160, 183, 208, 234, 263, 295, 333, 385};
/** @brief Native coefficient prefixes generated from320-bit arithmetic. */
static const long double inverse_grid_coefficients[385] = {
    /* Centre 0/16; 18 terms; tail below2^-81 on its nearest-centre interval. */
    0x0p+0L,     0xe.2dfc48da77b553dp-4L,     0x0p+0L,     0xe.d94fd97f72f1fbp-6L,
    0x0p+0L,     0x8.29e16055c8e283ap-6L,     0x0p+0L,     0xb.1423e23eed23de3p-7L,
    0x0p+0L,     0x8.5098c4e377bcdb9p-7L,     0x0p+0L,     0xd.3e42e44dd845af1p-8L,
    0x0p+0L,     0xa.f758ea447189347p-8L,     0x0p+0L,     0x9.55d4c5cc635e195p-8L,
    0x0p+0L,     0x8.1cc54835e84111ap-8L,
    /* Centre 1/16; 19 terms; tail below2^-81 on its nearest-centre interval. */
    0xe.31b4a8acbf0b774p-8L,     0xe.392982d252ec58bp-4L,     0xb.3781d10709c02b7p-8L,     0xf.2bb5e71530ed47fp-6L,
    0xa.6555dde07d896a2p-8L,     0x8.a046b630f165f09p-6L,     0xa.0a70b376c819c15p-8L,     0xc.4827b6973e853a9p-7L,
    0x9.e6bee285cb85424p-8L,     0x9.cc7626e65d35e82p-7L,     0x9.e5d298153a20fe9p-8L,     0x8.647b9bed2d347fcp-7L,
    0x9.ff0c798f060e646p-8L,     0xf.1a041fa4c284d5dp-8L,     0xa.2e4e6a96f7b18edp-8L,     0xe.170bb0ccfc15d1cp-8L,
    0xa.719938cb413ff93p-8L,     0xd.84acb0be66c811bp-8L,     0xa.c81810b7cabb6a1p-8L,
    /* Centre 2/16; 19 terms; tail below2^-81 on its nearest-centre interval. */
    0xe.3cf699e80557ea2p-7L,     0xe.5b2df3e9fe1d75fp-4L,     0xb.767987d1aed7146p-7L,     0x8.16294a6e5e80823p-5L,
    0xa.feafc299678af92p-7L,     0xa.1d793bcde8eb7a8p-6L,     0xb.27f0a8462a65c1ep-7L,     0x8.29db3a964476152p-6L,
    0xb.b7f291e60f76325p-7L,     0xf.0ec6de9e393f616p-7L,     0xc.a2b0e47566b9e72p-7L,     0xf.11810153582caa1p-7L,
    0xd.eae5c643fd786dap-7L,     0xf.e920175dc074799p-7L,     0xf.9b474f77c321b2p-7L,     0x8.b75ac9c1316599cp-6L,
    0x8.e272dddc189d494p-6L,     0x9.ce30a7cf161288fp-6L,     0xa.3f9a42bbef6f959p-6L,
    /* Centre 3/16; 20 terms; tail below2^-81 on its nearest-centre interval. */
    0xa.bc0af3281f28ce7p-6L,     0xe.958e4744941d77fp-4L,     0x8.eb39d3941e21e9bp-6L,     0x8.fcbe93f1e998d8p-5L,
    0x9.0ff029ed1cb3ea3p-6L,     0xc.f90e814b4600704p-6L,     0x9.f8036d92934c3ap-6L,     0xc.618f843b24d40d8p-6L,
    0xb.927fc163db0f7d1p-6L,     0xd.931ad6f9f738987p-6L,     0xd.ff0b709e5eb5186p-6L,     0x8.0c866cfe5159cfcp-5L,
    0x8.bdd31dacb232f05p-5L,     0xa.047e8e095221c63p-5L,     0xb.33d8b096ad55ac6p-5L,     0xc.dfa0055196a29b5p-5L,
    0xe.a74e3a3c3e83526p-5L,     0x8.761a94714284b53p-4L,     0x9.be51c4f0f92d93bp-4L,     0xb.4fe60b00a9359ccp-4L,
    /* Centre 4/16; 20 terms; tail below2^-81 on its nearest-centre interval. */
    0xe.6b8340eaffb8084p-6L,     0xe.eb057092286acd4p-4L,     0xc.8923c29e097c821p-6L,     0xa.66c443dcfd7e03bp-5L,
    0xd.d20431fe4268e08p-6L,     0x8.f51e83929d1fb42p-5L,     0x8.7dc898c89f2e308p-5L,     0xa.4a9ad55d98f2b33p-5L,
    0xb.3d32e44adba9568p-5L,     0xd.7ec42c0828dcc79p-5L,     0xf.b38ae71bddada15p-5L,     0x9.7fa617818b5097ep-4L,
    0xb.69cadbce15ab9a1p-4L,     0xd.f627128054ad358p-4L,     0x8.8c03cbd300b1a7bp-3L,     0xa.903b47d412b2f63p-3L,
    0xd.18239eb5b230eabp-3L,     0x8.2999770e45925f3p-2L,     0xa.3573d04a2657ef6p-2L,     0xc.d1a4150257a1e76p-2L,
    /* Centre 5/16; 21 terms; tail below2^-81 on its nearest-centre interval. */
    0x9.1a14ce2feb57bb8p-5L,     0xf.5fddf8c868ae8dep-4L,     0x8.67742a75f5db241p-5L,     0xc.86c9b052adeacd3p-5L,
    0xa.4f0932a87c139a9p-5L,     0xd.2b81a4c106a4a24p-5L,     0xe.8f5d230b805b428p-5L,     0x9.3147087f28532a9p-4L,
    0xb.48e107844a7f48dp-4L,     0xe.8026b6698996f55p-4L,     0x9.51507c13ac4dd95p-3L,     0xc.3491ccd378e6f1bp-3L,
    0x8.0a10b2ff72b4544p-2L,     0xa.b291f2bc9701819p-2L,     0xe.510570be24f6fe4p-2L,     0x9.a435032785f889bp-1L,
    0xd.0c60b683eed38a6p-1L,     0x8.decfb913e09824cp+0L,     0xc.1b5c4f85c2038fbp+0L,     0x8.4aa15409f8e8058p+1L,
    0xb.647f4d5bc9b4183p+1L,
    /* Centre 6/16; 21 terms; tail below2^-81 on its nearest-centre interval. */
    0xb.0f4b9f9dd0e6621p-5L,     0xf.fa8d3950db5baf2p-4L,     0xb.07c4ac05305197bp-5L,     0xf.b34f786359d9124p-5L,
    0xf.76730e706590e5dp-5L,     0xa.41a8015f4140b13p-4L,     0xc.e7ea5c7aef4c803p-4L,     0x8.c943de5e6072316p-3L,
    0xc.010d38e7641e81fp-3L,     0x8.6e54b3aa5d4becap-2L,     0xb.f6a8bfc2ae1693ep-2L,     0x8.9a903eb9cfc4912p-1L,
    0xc.7b9a1c96214fa19p-1L,     0x9.21b5b65bb3e1a0ep+0L,     0xd.72ecc5f054dec96p+0L,     0x9.f660d69dcbb88fbp+1L,
    0xe.d57fe57ce77e3acp+1L,     0xb.17e091976ebd9e4p+2L,     0x8.5416f1525eb57b4p+3L,     0xc.8ca5c75cebd6375p+3L,
    0x9.7c050c9c711758ep+4L,
    /* Centre 7/16; 22 terms; tail below2^-81 on its nearest-centre interval. */
    0xd.1ab11b4a508f8d5p-5L,     0x8.625ef89d7999b81p-3L,     0xe.64b39028d9f2c88p-5L,     0xa.41f04d164805158p-4L,
    0xb.df8d1df9b5532fep-4L,     0x8.78e5165613fc266p-3L,     0xc.0d01da4854009dap-3L,     0x9.0a50a8cac7aa42p-2L,
    0xd.c93668b0949248cp-2L,     0xa.bd18be6ad95f2ddp-1L,     0x8.79d1522f35341e6p+0L,     0xd.8ab77275f1d24e2p+0L,
    0xa.eb62143f4ad35fp+1L,     0x8.e043a343a8add52p+2L,     0xe.87152606f583d0dp+2L,     0xb.f560a362d682794p+3L,
    0x9.e4c27cfde4e7e13p+4L,     0x8.38be8871217f5fdp+5L,     0xd.b7dec56d281a69bp+5L,     0xb.7c1e915f65b281p+6L,
    0x9.a52b87bf67f6b06p+7L,     0x8.1f840c6640bf47fp+8L,
    /* Centre 8/16; 23 terms; tail below2^-81 on its nearest-centre interval. */
    0xf.430fdd926004f5dp-5L,     0x8.e692de9c15b7f17p-3L,     0x9.722b2470be82a4fp-4L,     0xe.07396ecac2f41eep-4L,
    0x9.7afc966f72bdf1p-3L,     0xe.f433a9d45a613e2p-3L,     0xc.11371d264ea8de4p-2L,     0xa.26e0b17811b51ebp-1L,
    0x8.b9558cf8a78d939p+0L,     0xf.48d9a3964128aa8p+0L,     0xd.941e919d01f30f8p+1L,     0xc.34567c4c42d30b2p+2L,
    0xb.12e054adc1e34b6p+3L,     0xa.20cf7a6cec01e58p+4L,     0x9.537c50adf22eb2ap+5L,     0x8.a33c411cc201945p+6L,
    0x8.0a5d034e1bc005bp+7L,     0xf.092100942fd9cb8p+7L,     0xe.1d0b3aa6e12f4abp+8L,     0xd.4b4868b6839379ep+9L,
    0xc.8fbaca70453457dp+10L,     0xb.e7140fe974b1fa1p+11L,     0xb.4ea4df270f2322ap+12L,
    /* Centre 9/16; 25 terms; tail below2^-81 on its nearest-centre interval. */
    0x8.c8c1f3ccc6d3261p-4L,     0x9.95743c27eb4f956p-3L,     0xc.9b4b65134ff9fedp-4L,     0xa.1cc218bb31e78e8p-3L,
    0x8.00eae752866d7d8p-2L,     0xe.4b8cc64f0231d25p-2L,     0xd.3d5fdbbcc032896p-1L,     0xc.b7932717b19410dp+0L,
    0xc.800e34a7df79a44p+1L,     0xc.84287a03776b98ap+2L,     0xc.b63d2ea258cbbfbp+3L,     0xd.0f783eb6b05b2fep+4L,
    0xd.8bd8c9ddffeb058p+5L,     0xe.2983fcb08f4c231p+6L,     0xe.e7fce3cbab7f704p+7L,     0xf.c7d0e35527d32f6p+8L,
    0x8.652f52f64acf54ep+10L,     0x8.f8dc330ce761f83p+11L,     0x9.a049eaddc231471p+12L,     0xa.5d22125339b3ab6p+13L,
    0xb.315d6e75e127feep+14L,     0xc.1f47054ddbf028fp+15L,     0xd.298157edf42b859p+16L,     0xe.530d81a84302a25p+17L,
    0xf.9f541e25f3f9693p+18L,
    /* Centre 10/16; 26 terms; tail below2^-81 on its nearest-centre interval. */
    0xa.09736df4ad80466p-4L,     0xa.8225ba53f81e626p-3L,     0x8.a8ad82d747ef6ddp-3L,     0xf.8e968e53e44950ep-3L,
    0xe.9820baddc43a747p-2L,     0xf.237b9168319871dp-1L,     0x8.32706505d207f52p+1L,     0x9.2f77b2245ff9fcdp+2L,
    0xa.8a15c475f79df2p+3L,     0xc.50bea09116eb286p+4L,     0xe.98dcd5d66ebd371p+5L,     0x8.c0315c945b6109ap+7L,
    0xa.976d8ba23821456p+8L,     0xc.ebdc93722b28a55p+9L,     0xf.deb55272b557339p+10L,     0x9.cd5dd68ffaee299p+12L,
    0xc.2b791f8263d6d05p+13L,     0xf.2d0e18db4c954fdp+14L,     0x9.7fd2af6766c000cp+16L,     0xb.eef14c8fdb9dcf3p+17L,
    0xf.09ac9e7fdda9092p+18L,     0x9.80614fc5153f5a1p+20L,     0xc.098fd56b90622bbp+21L,     0xf.4907c4139494b65p+22L,
    0x9.b9abf9f4504a04cp+24L,     0xc.664162732a838fbp+25L,
    /* Centre 11/16; 29 terms; tail below2^-81 on its nearest-centre interval. */
    0xb.6d3e768fb5c379dp-4L,     0xb.ce9cd024875f476p-3L,     0xc.71efd37af3c7b26p-3L,     0xd.080d3b2120004a3p-2L,
    0xe.d1dae0c5a0d06f4p-1L,     0x9.354a3b804d2987fp+1L,     0xb.fb6f12b6ab1603dp+2L,     0x8.0f2ebf0149d7836p+4L,
    0xb.1a33a286d376453p+5L,     0xf.92eb983c17a38d2p+6L,     0xb.14570f9d5ac3bf9p+8L,     0xf.f210d2268e12cddp+9L,
    0xb.9541581a09a715p+11L,     0x8.7b0bb04ac01d51dp+13L,     0xc.807ac68ae61251cp+14L,     0x9.44a57a81d1812c7p+16L,
    0xd.cf89523c68662cep+17L,     0xa.55c9408c3f7a1fdp+19L,     0xf.874dfb96fdde152p+20L,     0xb.b4ccb4fdc9ae9f6p+22L,
    0x8.da291dd176b8909p+24L,     0xd.6ce58d06ef23a66p+25L,     0xa.34d4285c58c0bcap+27L,     0xf.8dda909ff81a6a7p+28L,
    0xb.e07d58e04c0cbbap+30L,     0x9.1629cb25333aaebp+32L,     0xd.eda6a8b9e6f9158p+33L,     0xa.b149e494a3da1bbp+35L,
    0x8.38918d48877e909p+37L,
    /* Centre 12/16; 32 terms; tail below2^-81 on its nearest-centre interval. */
    0xd.03c487b595d082ap-4L,     0xd.bd7084e290e56f5p-3L,     0x9.990442139efbc54p-2L,     0xc.510712dcdef4c21p-1L,
    0x8.cfd38aaf87a5218p+1L,     0xd.afc7036e481669p+2L,     0xb.248f732236ef43ep+4L,     0x9.5fcb36c9ad90a76p+6L,
    0x8.135a6ffc4cc3b8dp+8L,     0xe.2ab1b952cc08d25p+9L,     0xc.9a686058ad9eaf3p+11L,     0xb.57337bd2290a00fp+13L,
    0xa.4cfd411bf26a248p+15L,     0x9.6e12ad53baead89p+17L,     0x8.b0cb863aeab1549p+19L,     0x8.0e28114f459318ap+21L,
    0xf.01ed78dc1a0eb1ap+22L,     0xe.0a913591998b905p+24L,     0xd.302ae046967c68cp+26L,     0xc.6dfad811f45a5c6p+28L,
    0xb.c03bf99c432f144p+30L,     0xb.23e67b02bc58c5fp+32L,     0xa.9683d0b5e8f4a4bp+34L,     0xa.160e52dfa99263ep+36L,
    0x9.a0d92553ff63fa8p+38L,     0x9.357e06f23a3b922p+40L,     0x8.d2cf6a05642dea7p+42L,     0x8.77cdb406145b4cep+44L,
    0x8.239ed73a2b0b367p+46L,     0xf.ab0f6498b813499p+47L,     0xf.19cd9411b48c515p+49L,     0xe.92601b63a792209p+51L,
    /* Centre 13/16; 38 terms; tail below2^-81 on its nearest-centre interval. */
    0xe.e95e08a15b065b2p-4L,     0x8.7308081f31316eep-2L,     0x8.511e275fa95a3c6p-1L,     0xe.0e9838d96478cffp+0L,
    0xd.784cc4d410863p+2L,     0xd.f5b9508edadf17bp+4L,     0xf.2b905af6285f5ap+6L,     0x8.83dd8b2038b9d57p+9L,
    0x9.c990a631bd35819p+11L,     0xb.73fcda2b8b94ff8p+13L,     0xd.9795112f3a521f8p+15L,     0x8.28436836e3ada7ep+18L,
    0x9.e2079a83611501fp+20L,     0xc.114baef0015c7ddp+22L,     0xe.d5506f5a8e310f7p+24L,     0x9.2b2a10f0b63b97ap+27L,
    0xb.640ead2c9c0f3e1p+29L,     0xe.36a4e87ad408072p+31L,     0x8.e6e6776edd53ec3p+34L,     0xb.3060c19d984beb1p+36L,
    0xe.1b5abbfb7d1d5dfp+38L,     0x8.eae13630a79b0b8p+41L,     0xb.4d7325c47a1c48cp+43L,     0xe.5bb52f2b0e7d22dp+45L,
    0x9.239b4175e9beb19p+48L,     0xb.a80ddd2f086b132p+50L,     0xe.e4bc72d099d9833p+52L,     0x9.87bef1b3afc2c55p+55L,
    0xc.371324ee8b614a5p+57L,     0xf.adaabf1fd614d26p+59L,     0xa.132ec952d6feaap+62L,     0xc.f6d0a67d433f0d4p+64L,
    0x8.59b78692d83ef2dp+67L,     0xa.c4d8f235d8dd4d9p+69L,     0xd.e6dfdcc513435a1p+71L,     0x8.fb4b29df7926619p+74L,
    0xb.9daec4d888536d4p+76L,     0xf.091f8168c219cecp+78L,
    /* Centre 14/16; 52 terms; tail below2^-81 on its nearest-centre interval. */
    0x8.ada4d3e1c7176f3p-3L,     0xb.7fc9bef99dcac8cp-2L,     0x8.f7143368efdf798p+0L,     0xb.4c9cd5664ba392bp+2L,
    0x8.268adec364a6673p+5L,     0xc.b0f4aaecc366d67p+7L,     0xa.5b9de2f03753bf1p+10L,     0x8.baf93ed19229406p+13L,
    0xf.10d3a4c673b8099p+15L,     0xd.3b7f29a398cfe0cp+18L,     0xb.c91c52cba687c75p+21L,     0xa.9da385dac840daep+24L,
    0x9.a6adfe6e66f2853p+27L,     0x8.d7a9c6c1abd5934p+30L,     0x8.27b7551541823e5p+33L,     0xf.20ccc03a0bafc43p+35L,
    0xe.19dcdba9b7ac961p+38L,     0xd.335e743ebf2c5b3p+41L,     0xc.67b9064ed44a836p+44L,     0xb.b289ea9de388b2ap+47L,
    0xb.10551b25746d9e2p+50L,     0xa.7e4d0c8ee492e93p+53L,     0x9.fa2a23f67781ce9p+56L,     0x9.820cf3fbe57927ap+59L,
    0x9.14680ec1575d012p+62L,     0x8.afef444e279e6e8p+65L,     0x8.538ad15880fa807p+68L,     0xf.fc9ae975651180dp+70L,
    0xf.5ed95dc5cb91ae7p+73L,     0xe.cc7546b75b553ffp+76L,     0xe.4442729c60d6df7p+79L,     0xd.c53c63a24bdaac8p+82L,
    0xd.4e7ffacbb7c1771p+85L,     0xc.df464ee4739b03bp+88L,     0xc.76e070b5b2910eap+91L,     0xc.14b3ec4a422ce85p+94L,
    0xb.b837e1ee207c571p+97L,     0xb.60f299c3ac43e42p+100L,     0xb.0e777b012a7f105p+103L,     0xa.c06554adc8e3cd3p+106L,
    0xa.7664e963b1cd0c1p+109L,     0xa.3027b279c5d49d2p+112L,     0x9.ed66d1358f926a5p+115L,     0x9.ade2266a6ac2a65p+118L,
    0x9.715f8a5193ea6aap+121L,     0x9.37aa1f84f3f576bp+124L,     0x9.0091bcebf22d2bfp+127L,     0x8.cbea6b229633b28p+130L,
    0x8.998bf279290058ap+133L,     0x8.695177248d21f7fp+136L,     0x8.3b19219b55bc073p+139L,     0x8.0ec3d16da09aae8p+142L,
};
/** @brief Native prefixes of1/n! for a separately bounded reduced exponential. */
static const long double inverse_exponential_coefficients[24] = {
    0x8p-3L,     0x8p-3L,     0x8p-4L,     0xa.aaaaaaaaaaaaaabp-6L,
    0xa.aaaaaaaaaaaaaabp-8L,     0x8.888888888888889p-10L,     0xb.60b60b60b60b60bp-13L,     0xd.00d00d00d00d00dp-16L,
    0xd.00d00d00d00d00dp-19L,     0xb.8ef1d2ab6399c7dp-22L,     0x9.3f27dbbc4fae397p-25L,     0xd.7322b3faa271c7fp-29L,
    0x8.f76c77fc6c4bdaap-32L,     0xb.092309d43684be5p-36L,     0xc.9cba54603e4e906p-40L,     0xd.73f9f399dc0f88fp-44L,
    0xd.73f9f399dc0f88fp-48L,     0xc.a963b81856a5359p-52L,     0xb.413c31dcbecbbdep-56L,     0x9.7a4da340a0ab926p-60L,
    0xf.2a15d201011283dp-65L,     0xb.8dc77b6e7ab8c5fp-69L,     0x8.671cb6dbfc294a3p-73L,     0xb.b0da098b1c0ceccp-78L,
};
