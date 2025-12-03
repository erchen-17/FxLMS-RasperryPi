#include "audio_io.h"
#include <stdio.h>

int AudioIO_openStream(PaStream **stream, const AudioIO_Params *params, //open IO_stream
                       PaStreamCallback *callback, void *userData)
{
    PaError err;
    err = Pa_Initialize();
    if (err != paNoError) {
        fprintf(stderr, "PortAudio init error: %s\n", Pa_GetErrorText(err));
        return err;
    }

    PaStreamParameters inputParams, outputParams;

    int inputDevice = (params->inputDevice < 0) ? Pa_GetDefaultInputDevice() : params->inputDevice;
    int outputDevice = (params->outputDevice < 0) ? Pa_GetDefaultOutputDevice() : params->outputDevice;

    inputParams.device = inputDevice;
    inputParams.channelCount = params->inputChannels;
    inputParams.sampleFormat = paFloat32;
    inputParams.suggestedLatency = Pa_GetDeviceInfo(inputDevice)->defaultLowInputLatency;
    inputParams.hostApiSpecificStreamInfo = NULL;

    outputParams.device = outputDevice;
    outputParams.channelCount = params->outputChannels;
    outputParams.sampleFormat = paFloat32;
    outputParams.suggestedLatency = Pa_GetDeviceInfo(outputDevice)->defaultLowOutputLatency;
    outputParams.hostApiSpecificStreamInfo = NULL;

    err = Pa_OpenStream(stream,
                        &inputParams,
                        &outputParams,
                        params->sampleRate,
                        params->framesPerBuffer,
                        paClipOff,
                        callback,
                        userData);

    if (err != paNoError) {
        fprintf(stderr, "OpenStream error: %s\n", Pa_GetErrorText(err));
        return err;
    }

    return paNoError;
}

int AudioIO_openMultiInputStream(
        PaStream **streams,
        int inputDeviceCount,
        const int *inputDevices,
        const AudioIO_Params *params,
        PaStreamCallback *callback,
        void *userData)
{
    PaError err = Pa_Initialize();
    if (err != paNoError) {
        fprintf(stderr, "PortAudio init error: %s\n",
                Pa_GetErrorText(err));
        return err;
    }

    for (int i = 0; i < inputDeviceCount; i++) {

        int device = inputDevices[i] < 0
                     ? Pa_GetDefaultInputDevice()
                     : inputDevices[i];

        PaStreamParameters inputParams;
        inputParams.device = device;
        inputParams.channelCount = params->inputChannels;
        inputParams.sampleFormat = paFloat32;
        inputParams.suggestedLatency =
            Pa_GetDeviceInfo(device)->defaultLowInputLatency;
        inputParams.hostApiSpecificStreamInfo = NULL;

        // 输出参数（保持不变）
        PaStreamParameters outputParams;
        int outputDevice = (params->outputDevice < 0)
                           ? Pa_GetDefaultOutputDevice()
                           : params->outputDevice;

        outputParams.device = outputDevice;
        outputParams.channelCount = params->outputChannels;
        outputParams.sampleFormat = paFloat32;
        outputParams.suggestedLatency =
            Pa_GetDeviceInfo(outputDevice)->defaultLowOutputLatency;
        outputParams.hostApiSpecificStreamInfo = NULL;

        err = Pa_OpenStream(&streams[i],
                            &inputParams,
                            &outputParams,
                            params->sampleRate,
                            params->framesPerBuffer,
                            paClipOff,
                            callback,
                            userData);

        if (err != paNoError) {
            fprintf(stderr, "OpenStream error for input[%d]: %s\n",
                    i, Pa_GetErrorText(err));
            return err;
        }
    }

    return paNoError;
}


int AudioIO_startStream(PaStream *stream)
{
    PaError err = Pa_StartStream(stream);
    if (err != paNoError)
        fprintf(stderr, "StartStream error: %s\n", Pa_GetErrorText(err));
    return err;
}

void AudioIO_closeStream(PaStream *stream)
{
    Pa_StopStream(stream);
    Pa_CloseStream(stream);
    Pa_Terminate();
}
