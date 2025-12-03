#ifndef AUDIO_IO_H
#define AUDIO_IO_H

#include <portaudio.h>

typedef struct {
    int sampleRate;
    int framesPerBuffer;
    int inputChannels;
    int outputChannels;
    int inputDevice;
    int outputDevice;
} AudioIO_Params;

int AudioIO_openStream(PaStream **stream, const AudioIO_Params *params,
                       PaStreamCallback *callback, void *userData);

int AudioIO_startStream(PaStream *stream);

void AudioIO_closeStream(PaStream *stream);

int AudioIO_openMultiInputStream(
    PaStream **streams,     // 多个 stream 的输出指针数组
    int inputDeviceCount,   // 输入设备数量
    const int *inputDevices,// 输入设备列表
    const AudioIO_Params *params,
    PaStreamCallback *callback,
    void *userData);

#endif
