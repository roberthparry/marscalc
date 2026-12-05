/**
 * @file generate_calc_click.c
 * @brief Reproduce the calculator's short, original PCM key-click asset.
 *
 * Reproduces the selected B3d4d2 click: an original synthesis with a rounded body and a soft onset, rather
 * than a recording of a physical calculator. Rapidly damped body modes and filtered noise avoid a sustained
 * note. The quiet peak is one quarter of full scale. The 28 ms sound starts immediately, with a smooth
 * sub-millisecond onset and no silent lead-in.
 * Peak normalisation keeps its level reproducible; runtime audio stays prepared between presses.
 * The developer target writes one portable little-endian WAV through the native file API. Ordinary builds
 * and installations copy the packaged asset; launching the calculator never synthesises or writes audio.
 */
#include <math.h>
#include <stdint.h>

#include "file-t.h"
#include "string-t.h"

static void click_u16(unsigned char *out, uint16_t value)
{
    out[0] = value;
    out[1] = value >> 8;
}

static void click_u32(unsigned char *out, uint32_t value)
{
    click_u16(out, value);
    click_u16(out + 2, value >> 16);
}

static const struct {
    double low, high, low_decay, high_decay, noise_decay, attack, filter, body_filter, shell, noise;
} click_shape = {
    .low = 450,
    .high = 900,
    .low_decay = 0.00115,
    .high_decay = 0.00050,
    .noise_decay = 0.00110,
    .attack = 0.00011,
    .filter = 0.62,
    .body_filter = 0.73,
    .shell = 0.80,
    .noise = 1.10,
};

/* Write one deterministic mono 48 kHz, signed 16-bit PCM click to the requested asset filename. */
int main(int argc, char **argv)
{
    if (argc != 2)
        return 2;
    enum { RATE = 48000, BODY = 1344, BYTES = BODY * 2 };
    unsigned char wav[44 + BYTES] = "RIFF\0\0\0\0WAVEfmt ";
    click_u32(wav + 4, 36 + BYTES);
    click_u32(wav + 16, 16);
    click_u16(wav + 20, 1);
    click_u16(wav + 22, 1);
    click_u32(wav + 24, RATE);
    click_u32(wav + 28, RATE * 2);
    click_u16(wav + 32, 2);
    click_u16(wav + 34, 16);
    wav[36] = 'd'; wav[37] = 'a'; wav[38] = 't'; wav[39] = 'a';
    click_u32(wav + 40, BYTES);
    uint32_t random = UINT32_C(0x4d415253);
    double noise = 0, body = 0, peak = 0, samples[BODY];
    const double circle = 2 * acos(-1);
    for (unsigned i = 0; i < BODY; ++i) {
        double t = (double)i / RATE, fade = 1 - (double)i / (BODY - 1);
        random ^= random << 13;
        random ^= random >> 17;
        random ^= random << 5;
        noise = click_shape.filter * noise +
                (1 - click_shape.filter) * ((double)random / UINT32_MAX * 2 - 1);
        body = click_shape.body_filter * body + (1 - click_shape.body_filter) * noise;
        double attack = 1 - exp(-t / click_shape.attack);
        double shell = click_shape.shell * sin(circle * click_shape.low * t) * exp(-t / click_shape.low_decay) +
                       click_shape.shell * 0.5 * sin(circle * click_shape.high * t) * exp(-t / click_shape.high_decay);
        samples[i] = attack * fade * fade *
                     (shell + click_shape.noise * body * exp(-t / click_shape.noise_decay));
        peak = fmax(peak, fabs(samples[i]));
    }
    for (unsigned i = 0; i < BODY; ++i)
        click_u16(wav + 44 + i * 2,
                  (uint16_t)(int16_t)lrint(samples[i] * (peak ? 0.25 / peak : 0) * 32767));
    string_t *path = string_new_with(argv[1]);
    file_t *file = path ? file_new(path) : NULL;
    bool ok = file && file_write_all_bytes(file, wav, sizeof wav);
    file_free(file);
    string_free(path);
    return !ok;
}
