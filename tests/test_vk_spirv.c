/*
 * Roda os shaders do emissor SPIR-V num dispositivo Vulkan e compara bit a
 * bit com snam_ir_eval_f32. Sem dispositivo com os recursos necessários,
 * devolve 77 (o ctest marca como pulado).
 *
 * Também roda a versão "relaxada" (sem NoContraction e sem RTE), só para
 * mostrar quantos resultados mudam quando o driver fica livre.
 */
#include <string.h>
#include <vulkan/vulkan.h>
#include "snam/snam.h"
#include "spv_cases.h"
#include "check.h"

#define SKIP 77

typedef struct {
    VkInstance inst;
    VkPhysicalDevice phys;
    VkDevice dev;
    VkQueue queue;
    uint32_t qfam;
    VkPhysicalDeviceMemoryProperties mem;
    int denorm_preserve;
    char name[VK_MAX_PHYSICAL_DEVICE_NAME_SIZE];
} vk;

static int vk_open(vk *v) {
    memset(v, 0, sizeof *v);
    const VkApplicationInfo app = {.sType = VK_STRUCTURE_TYPE_APPLICATION_INFO,
                                   .pApplicationName = "snam", .apiVersion = VK_API_VERSION_1_2};
    const VkInstanceCreateInfo ici = {.sType = VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO, .pApplicationInfo = &app};
    if (vkCreateInstance(&ici, NULL, &v->inst) != VK_SUCCESS) return 0;
    uint32_t n = 0;
    vkEnumeratePhysicalDevices(v->inst, &n, NULL);
    VkPhysicalDevice devs[16];
    if (n > 16) n = 16;
    vkEnumeratePhysicalDevices(v->inst, &n, devs);
    for (uint32_t d = 0; d < n && !v->phys; d++) {
        VkPhysicalDeviceProperties props;
        vkGetPhysicalDeviceProperties(devs[d], &props);
        if (props.apiVersion < VK_API_VERSION_1_2) continue;
        VkPhysicalDeviceFloatControlsProperties fc = {.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FLOAT_CONTROLS_PROPERTIES};
        VkPhysicalDeviceProperties2 p2 = {.sType = VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_PROPERTIES_2, .pNext = &fc};
        vkGetPhysicalDeviceProperties2(devs[d], &p2);
        if (!fc.shaderRoundingModeRTEFloat32 || !fc.shaderSignedZeroInfNanPreserveFloat32) continue;
        uint32_t nq = 0;
        vkGetPhysicalDeviceQueueFamilyProperties(devs[d], &nq, NULL);
        VkQueueFamilyProperties qs[16];
        if (nq > 16) nq = 16;
        vkGetPhysicalDeviceQueueFamilyProperties(devs[d], &nq, qs);
        for (uint32_t q = 0; q < nq; q++)
            if (qs[q].queueFlags & VK_QUEUE_COMPUTE_BIT) {
                v->phys = devs[d];
                v->qfam = q;
                v->denorm_preserve = fc.shaderDenormPreserveFloat32 != 0;
                memcpy(v->name, props.deviceName, sizeof v->name);
                break;
            }
    }
    if (!v->phys) return 0;
    const float prio = 1.0f;
    const VkDeviceQueueCreateInfo qci = {.sType = VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO,
                                         .queueFamilyIndex = v->qfam, .queueCount = 1, .pQueuePriorities = &prio};
    const VkDeviceCreateInfo dci = {.sType = VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO,
                                    .queueCreateInfoCount = 1, .pQueueCreateInfos = &qci};
    if (vkCreateDevice(v->phys, &dci, NULL, &v->dev) != VK_SUCCESS) return 0;
    vkGetDeviceQueue(v->dev, v->qfam, 0, &v->queue);
    vkGetPhysicalDeviceMemoryProperties(v->phys, &v->mem);
    return 1;
}

static void vk_close(vk *v) {
    if (v->dev) vkDestroyDevice(v->dev, NULL);
    if (v->inst) vkDestroyInstance(v->inst, NULL);
}

typedef struct { VkBuffer buf; VkDeviceMemory mem; void *map; } vbuf;

static int vbuf_make(vk *v, vbuf *b, VkDeviceSize size) {
    const VkBufferCreateInfo bci = {.sType = VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO, .size = size,
                                    .usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
                                    .sharingMode = VK_SHARING_MODE_EXCLUSIVE};
    if (vkCreateBuffer(v->dev, &bci, NULL, &b->buf) != VK_SUCCESS) return 0;
    VkMemoryRequirements req;
    vkGetBufferMemoryRequirements(v->dev, b->buf, &req);
    const VkMemoryPropertyFlags want = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT;
    uint32_t type = UINT32_MAX;
    for (uint32_t t = 0; t < v->mem.memoryTypeCount; t++)
        if ((req.memoryTypeBits & (1u << t)) && (v->mem.memoryTypes[t].propertyFlags & want) == want) { type = t; break; }
    if (type == UINT32_MAX) return 0;
    const VkMemoryAllocateInfo mai = {.sType = VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO,
                                      .allocationSize = req.size, .memoryTypeIndex = type};
    if (vkAllocateMemory(v->dev, &mai, NULL, &b->mem) != VK_SUCCESS) return 0;
    vkBindBufferMemory(v->dev, b->buf, b->mem, 0);
    return vkMapMemory(v->dev, b->mem, 0, VK_WHOLE_SIZE, 0, &b->map) == VK_SUCCESS;
}
static void vbuf_free(vk *v, vbuf *b) {
    if (b->mem) { vkUnmapMemory(v->dev, b->mem); vkFreeMemory(v->dev, b->mem, NULL); }
    if (b->buf) vkDestroyBuffer(v->dev, b->buf, NULL);
}

/* Roda o módulo: in (ou NULL na grade) → out. groups: grupos em x e y. */
static int vk_run(vk *v, const uint32_t *code, size_t nwords, const vbuf *in, const vbuf *out,
                  const uint32_t pc[2], uint32_t gx, uint32_t gy) {
    int ok = 0;
    VkShaderModule sm = VK_NULL_HANDLE;
    VkDescriptorSetLayout dsl = VK_NULL_HANDLE;
    VkPipelineLayout pl = VK_NULL_HANDLE;
    VkPipeline pipe = VK_NULL_HANDLE;
    VkDescriptorPool dp = VK_NULL_HANDLE;
    VkCommandPool cp = VK_NULL_HANDLE;
    VkFence fence = VK_NULL_HANDLE;

    const VkShaderModuleCreateInfo smci = {.sType = VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO,
                                           .codeSize = nwords * 4, .pCode = code};
    if (vkCreateShaderModule(v->dev, &smci, NULL, &sm) != VK_SUCCESS) goto done;
    const VkDescriptorSetLayoutBinding binds[2] = {
        {.binding = 0, .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, .descriptorCount = 1,
         .stageFlags = VK_SHADER_STAGE_COMPUTE_BIT},
        {.binding = 1, .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, .descriptorCount = 1,
         .stageFlags = VK_SHADER_STAGE_COMPUTE_BIT}};
    const VkDescriptorSetLayoutCreateInfo dslci = {.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO,
                                                   .bindingCount = 2, .pBindings = binds};
    if (vkCreateDescriptorSetLayout(v->dev, &dslci, NULL, &dsl) != VK_SUCCESS) goto done;
    const VkPushConstantRange pcr = {.stageFlags = VK_SHADER_STAGE_COMPUTE_BIT, .offset = 0, .size = 8};
    const VkPipelineLayoutCreateInfo plci = {.sType = VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO,
                                             .setLayoutCount = 1, .pSetLayouts = &dsl,
                                             .pushConstantRangeCount = 1, .pPushConstantRanges = &pcr};
    if (vkCreatePipelineLayout(v->dev, &plci, NULL, &pl) != VK_SUCCESS) goto done;
    const VkComputePipelineCreateInfo cpci = {
        .sType = VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO,
        .stage = {.sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO,
                  .stage = VK_SHADER_STAGE_COMPUTE_BIT, .module = sm, .pName = "main"},
        .layout = pl};
    if (vkCreateComputePipelines(v->dev, VK_NULL_HANDLE, 1, &cpci, NULL, &pipe) != VK_SUCCESS) goto done;
    const VkDescriptorPoolSize ps = {.type = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, .descriptorCount = 2};
    const VkDescriptorPoolCreateInfo dpci = {.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO,
                                             .maxSets = 1, .poolSizeCount = 1, .pPoolSizes = &ps};
    if (vkCreateDescriptorPool(v->dev, &dpci, NULL, &dp) != VK_SUCCESS) goto done;
    VkDescriptorSet ds;
    const VkDescriptorSetAllocateInfo dsai = {.sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO,
                                              .descriptorPool = dp, .descriptorSetCount = 1, .pSetLayouts = &dsl};
    if (vkAllocateDescriptorSets(v->dev, &dsai, &ds) != VK_SUCCESS) goto done;
    const VkDescriptorBufferInfo bi[2] = {{(in ? in : out)->buf, 0, VK_WHOLE_SIZE}, {out->buf, 0, VK_WHOLE_SIZE}};
    const VkWriteDescriptorSet wr[2] = {
        {.sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET, .dstSet = ds, .dstBinding = 0, .descriptorCount = 1,
         .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, .pBufferInfo = &bi[0]},
        {.sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET, .dstSet = ds, .dstBinding = 1, .descriptorCount = 1,
         .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, .pBufferInfo = &bi[1]}};
    vkUpdateDescriptorSets(v->dev, 2, wr, 0, NULL);

    const VkCommandPoolCreateInfo cpi = {.sType = VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO, .queueFamilyIndex = v->qfam};
    if (vkCreateCommandPool(v->dev, &cpi, NULL, &cp) != VK_SUCCESS) goto done;
    VkCommandBuffer cb;
    const VkCommandBufferAllocateInfo cbai = {.sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO,
                                              .commandPool = cp, .level = VK_COMMAND_BUFFER_LEVEL_PRIMARY,
                                              .commandBufferCount = 1};
    if (vkAllocateCommandBuffers(v->dev, &cbai, &cb) != VK_SUCCESS) goto done;
    const VkCommandBufferBeginInfo cbbi = {.sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO,
                                           .flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT};
    vkBeginCommandBuffer(cb, &cbbi);
    vkCmdBindPipeline(cb, VK_PIPELINE_BIND_POINT_COMPUTE, pipe);
    vkCmdBindDescriptorSets(cb, VK_PIPELINE_BIND_POINT_COMPUTE, pl, 0, 1, &ds, 0, NULL);
    vkCmdPushConstants(cb, pl, VK_SHADER_STAGE_COMPUTE_BIT, 0, 8, pc);
    vkCmdDispatch(cb, gx, gy, 1);
    const VkMemoryBarrier mb = {.sType = VK_STRUCTURE_TYPE_MEMORY_BARRIER,
                                .srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT, .dstAccessMask = VK_ACCESS_HOST_READ_BIT};
    vkCmdPipelineBarrier(cb, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_HOST_BIT, 0, 1, &mb, 0, NULL, 0, NULL);
    vkEndCommandBuffer(cb);
    const VkFenceCreateInfo fci = {.sType = VK_STRUCTURE_TYPE_FENCE_CREATE_INFO};
    if (vkCreateFence(v->dev, &fci, NULL, &fence) != VK_SUCCESS) goto done;
    const VkSubmitInfo si = {.sType = VK_STRUCTURE_TYPE_SUBMIT_INFO, .commandBufferCount = 1, .pCommandBuffers = &cb};
    if (vkQueueSubmit(v->queue, 1, &si, fence) != VK_SUCCESS) goto done;
    ok = vkWaitForFences(v->dev, 1, &fence, VK_TRUE, UINT64_C(60000000000)) == VK_SUCCESS;
done:
    if (fence) vkDestroyFence(v->dev, fence, NULL);
    if (cp) vkDestroyCommandPool(v->dev, cp, NULL);
    if (dp) vkDestroyDescriptorPool(v->dev, dp, NULL);
    if (pipe) vkDestroyPipeline(v->dev, pipe, NULL);
    if (pl) vkDestroyPipelineLayout(v->dev, pl, NULL);
    if (dsl) vkDestroyDescriptorSetLayout(v->dev, dsl, NULL);
    if (sm) vkDestroyShaderModule(v->dev, sm, NULL);
    return ok;
}

static int same_bits(float a, float b) {
    if (a != a && b != b) return 1;     /* NaN: o padrão de bits pode variar */
    return memcmp(&a, &b, sizeof a) == 0;
}

/* Modo buffer: count elementos com entradas em [-2, 2]. Devolve diferenças. */
static long run_buffer(vk *v, snam_ir *ir, unsigned flags, uint32_t count) {
    const uint32_t nin = ir->ninputs ? ir->ninputs : 1, nout = ir->noutputs;
    vbuf in = {0}, out = {0};
    long diff = -1;
    uint32_t *w = NULL;
    size_t nw = 0;
    if (snam_ir_emit_spirv(ir, flags, &w, &nw)) return -1;
    if (!vbuf_make(v, &in, (VkDeviceSize)count * nin * 4) || !vbuf_make(v, &out, (VkDeviceSize)count * nout * 4))
        goto done;
    float *fin = in.map, *fout = out.map;
    for (size_t k = 0; k < (size_t)count * nin; k++) {
        const uint64_t r = spv_rnd();
        fin[k] = (float)((double)(r >> 11) * 0x1p-53 * 4.0 - 2.0);
    }
    const uint32_t pc[2] = {count, 0};
    if (!vk_run(v, w, nw, &in, &out, pc, (count + 63) / 64, 1)) goto done;
    diff = 0;
    float ref[16];
    for (uint32_t e = 0; e < count; e++) {
        if (snam_ir_eval_f32(ir, fin + (size_t)e * nin, ref)) { diff = -1; break; }
        for (uint32_t k = 0; k < nout; k++) diff += !same_bits(ref[k], fout[(size_t)e * nout + k]);
    }
done:
    vbuf_free(v, &in);
    vbuf_free(v, &out);
    free(w);
    return diff;
}

/* Modo grade: (i, j) do gl_GlobalInvocationID, w × h vértices. */
static long run_grid(vk *v, snam_ir *ir, unsigned flags, uint32_t wd, uint32_t ht) {
    const uint32_t nout = ir->noutputs;
    vbuf out = {0};
    long diff = -1;
    uint32_t *w = NULL;
    size_t nw = 0;
    if (snam_ir_emit_spirv(ir, flags | SNAM_SPV_GRID2D, &w, &nw)) return -1;
    if (!vbuf_make(v, &out, (VkDeviceSize)wd * ht * nout * 4)) goto done;
    const uint32_t pc[2] = {wd, ht};
    if (!vk_run(v, w, nw, NULL, &out, pc, (wd + 7) / 8, (ht + 7) / 8)) goto done;
    diff = 0;
    const float *fout = out.map;
    float ref[16];
    for (uint32_t y = 0; y < ht; y++)
        for (uint32_t x = 0; x < wd; x++) {
            const float ij[2] = {(float)x, (float)y};
            if (snam_ir_eval_f32(ir, ij, ref)) { diff = -1; goto done; }
            for (uint32_t k = 0; k < nout; k++)
                diff += !same_bits(ref[k], fout[((size_t)y * wd + x) * nout + k]);
        }
done:
    vbuf_free(v, &out);
    free(w);
    return diff;
}

int main(void) {
    vk v;
    if (!vk_open(&v)) {
        vk_close(&v);
        printf("sem dispositivo Vulkan 1.2 com RTE em f32: teste pulado\n");
        return SKIP;
    }
    printf("dispositivo: %s (subnormais preservados: %s)\n", v.name, v.denorm_preserve ? "sim" : "não");
    snam_ir ir;
    long d, dr;

    snam_ir_init(&ir);
    spv_case_poly(&ir);
    d = run_buffer(&v, &ir, 0, 1u << 20);
    dr = run_buffer(&v, &ir, SNAM_SPV_RELAXED, 1u << 20);
    printf("polinômio, 2^20 entradas: estrito %ld diferenças, relaxado %ld\n", d, dr);
    CHECK(d == 0);
    CHECK(dr >= 0);
    snam_ir_clear(&ir);

    snam_ir_init(&ir);
    spv_case_tri(&ir, 8);
    d = run_grid(&v, &ir, 0, 257, 257);
    dr = run_grid(&v, &ir, SNAM_SPV_RELAXED, 257, 257);
    printf("grade triangular 257×257 a partir de (i, j): estrito %ld diferenças, relaxado %ld\n", d, dr);
    CHECK(d == 0);
    CHECK(dr >= 0);
    snam_ir_clear(&ir);

    long total = 0;
    for (int k = 0; k < 24; k++) {
        snam_ir_init(&ir);
        spv_case_random(&ir, 1 + (unsigned)(k % 3), 24, 1 + (unsigned)(k % 3));
        d = run_buffer(&v, &ir, 0, 1u << 14);
        CHECK(d == 0);
        if (d > 0) printf("grafo aleatório %d: %ld diferenças\n", k, d);
        total += d > 0 ? d : 0;
        snam_ir_clear(&ir);
    }
    printf("24 grafos aleatórios: %ld diferenças\n", total);
    vk_close(&v);
    CHECK_DONE();
}
